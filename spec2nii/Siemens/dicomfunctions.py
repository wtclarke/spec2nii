"""spec2nii module containing functions specific to interpreting Siemens DICOM
Author: William Clarke <william.clarke@ndcn.ox.ac.uk>
Copyright (C) 2020 University of Oxford
"""
from datetime import datetime
import re
import warnings

import numpy as np
import nibabel.nicom.dicomwrappers
from nibabel.nicom import csareader as csar

from mapvbvd.read_twix_hdr import parse_buffer

from nifti_mrs.create_nmrs import gen_nifti_mrs_hdr_ext
from nifti_mrs.hdr_ext import Hdr_Ext

from spec2nii.dcm2niiOrientation.orientationFuncs import dcm_to_nifti_orientation
from spec2nii import __version__ as spec2nii_ver


class inconsistentDataError(Exception):
    pass


class missingTagError(Exception):
    pass


class IncompatibleSOPClassUID(Exception):
    pass


class CSINotHandledError(Exception):
    pass


class ExperimentalConversionError(Exception):
    pass


# Currently tested XA and XB versions
xa_verified_versions = ('20', '30', '50', '60')
xb_verified_versions = ()


def get_dicom_type(img):
    """Determine siemens DICOM type

    :param img: DICOM image object
    :type img: nibabel.nicom.dicomwrappers.SiemensWrapper
    :raises IncompatibleSOPClassUID: Raised if not a Siemens Syngo Non Image Storage or MRSpectroscopyStorage dicom file
    :return: String 'xa', 'vx' or 'xb'
    :rtype: str
    """
    software_version = _get_software_version(img.dcm_data)
    if img.dcm_data.SOPClassUID == '1.3.12.2.1107.5.9.1':
        return 'vx'
    elif img.dcm_data.SOPClassUID == '1.2.840.10008.5.1.4.1.1.4.2':
        if re.search(r'Syngo MR XB(\d{2})', software_version, re.IGNORECASE):
            return 'xb'
        else:
            return 'xa'
    else:
        if img.dcm_data.SOPClassUID == '1.2.840.10008.5.1.4.1.1.4':
            raise IncompatibleSOPClassUID(
                f'spec2nii detected SOPClassUID {img.dcm_data.SOPClassUID}.'
                ' This normally contains MR imaging (not spectroscopy) data.'
                f' This data was collected on a {software_version} baseline scanner.'
                f' spec2nii is tested on VA-VE, , {", ".join("XA" + v for v in xa_verified_versions)}'
                ' DICOM files, plus experimental support for XB10.')
        else:
            raise IncompatibleSOPClassUID(
                'spec2nii does not recognise this SOPClassUID'
                f' {img.dcm_data.SOPClassUID} as MRS data.'
                f' This data was collected on a {software_version} baseline scanner.'
                f' spec2nii is tested on VA-VE, , {", ".join("XA" + v for v in xa_verified_versions)}'
                ' DICOM files, plus experimental support for XB10.')


def check_dicom_version(img, allow_experimental=False):
    """Verify siemens software version is in the supported list

    :param img: Siemens DICOM image object
    :type img: nibabel.nicom.dicomwrappers.SiemensWrapper
    :param allow_experimental: Allow experimental conversion of Siemens DICOM data
    :type allow_experimental: bool
    :raises ExperimentalConversionError: Raised if an unverified version is used
    """
    software_version = _get_software_version(img.dcm_data)
    dicom_type = get_dicom_type(img)
    if dicom_type not in ('xa', 'xb'):
        return

    # TODO consider adding a negative lookahead of a 3rd digit: (?!\d)
    # For XA, check if version exceeds the maximum of the verified version
    if (versionDigits := re.search(r'syngo MR XA(\d{2})', software_version, re.IGNORECASE)):
        if int(versionDigits.group(1)) > max(map(int, xa_verified_versions)) and not allow_experimental:
            raise ExperimentalConversionError(
                f'Conversion of Siemens XA{versionDigits.group(1)} DICOM data is experimental.'
                " Use '--allow_experimental' with the dicom subcommand to enable conversion.")
        elif int(versionDigits.group(1)) > max(map(int, xa_verified_versions)):
            warnings.warn(
                f'Conversion of Siemens XA{versionDigits.group(1)} DICOM data is experimental.'
                f' spec2nii is tested on {", ".join("XA" + v for v in xa_verified_versions)}.'
                ' Please verify the output carefully.')
    # For XB, check if version matches exactly any of the verified versions
    elif (versionDigits := re.search(r'Syngo MR XB(\d{2})', software_version, re.IGNORECASE)):
        if versionDigits.group(1) not in xb_verified_versions and not allow_experimental:
            raise ExperimentalConversionError(
                f'Conversion of Siemens XB{versionDigits.group(1)} DICOM data is experimental.'
                " Use '--allow_experimental' with the dicom subcommand to enable conversion.")
        elif versionDigits.group(1) not in xb_verified_versions:
            warnings.warn(
                f'Conversion of Siemens XB{versionDigits.group(1)} DICOM data is experimental.'
                f' spec2nii is tested on {", ".join("XB" + v for v in xb_verified_versions)}.'
                ' Please verify the output carefully.')


def svs_or_CSI(img):
    """Identify from the csa headers whether data is CSI or SVS."""
    dicom_type = get_dicom_type(img)
    if dicom_type == 'vx':
        rows = img.csa_header['tags']['Rows']['items'][0]
        cols = img.csa_header['tags']['Columns']['items'][0]
        slices = img.csa_header['tags']['NumberOfFrames']['items'][0]
    elif dicom_type in ('xa', 'xb'):
        spec_fov_geom = img.dcm_data.SharedFunctionalGroupsSequence[0].MRSpectroscopyFOVGeometrySequence[0]
        rows = spec_fov_geom.SpectroscopyAcquisitionPhaseRows
        cols = spec_fov_geom.SpectroscopyAcquisitionPhaseColumns
        slices = spec_fov_geom.SpectroscopyAcquisitionOutOfPlanePhaseSteps

    if np.prod([rows, cols, slices]) > 1.0:
        return 'CSI'
    else:
        return 'SVS'


def _get_software_version(dcm_data):
    if hasattr(dcm_data, 'SoftwareVersions'):
        software_version = dcm_data.SoftwareVersions
    else:
        software_version = 'Unknown'
    return software_version


def _is_vienna_crt(img):
    """Returns True if sequence is identified as Vienna's CRT sequence
    """
    ptrn = re.compile(r'_ViennaCrt_')
    return True if ptrn.search(img.dcm_data.ProtocolName) else False


def multi_file_dicom(files_in, fname_out, tag, verbose, allow_experimental=False):
    """Parse a list of Siemens DICOM files"""

    # Convert each file (combine after)
    data_list = []
    has_transients = False
    orientation_list = []
    dwelltime_list = []
    meta_list = []
    series_num = []
    inst_num = []
    reference = []
    str_suffix = []
    mainStr = ''
    first_mrs_dcm_found = False
    for idx, fn in enumerate(files_in):
        if verbose:
            print(f'Converting dicom file {fn}')

        img = nibabel.nicom.dicomwrappers.wrapper_from_file(fn)

        try:
            check_dicom_version(img, allow_experimental=allow_experimental)
            mrs_type = svs_or_CSI(img)
        except IncompatibleSOPClassUID as exc:
            if len(files_in) == 1:
                raise exc
            else:
                print(f'Skipping {fn}.')
                print('Raised IncompatibleSOPClassUID error. Moving to next file.')
                print(f'Message: {str(exc)}\n')
                continue

        if mrs_type == 'SVS':
            specDataCmplx, orientation, dwelltime, meta_obj = process_siemens_svs(img, verbose=verbose)

            newshape = (1, 1, 1) + specDataCmplx.shape
            specDataCmplx = specDataCmplx.reshape(newshape)

        else:
            specDataCmplx, orientation, dwelltime, meta_obj = process_siemens_csi(img, verbose=verbose)

        data_list.append(specDataCmplx)
        has_transients = has_transients or int(getattr(img.dcm_data, 'NumberOfFrames', 1)) > 1
        orientation_list.append(orientation)
        dwelltime_list.append(dwelltime)
        meta_list.append(meta_obj)

        try:
            series_num.append(int(img.dcm_data.SeriesNumber))
        except TypeError:
            # If offline reconstruction has been used, it is possible that
            # SeriesNumber (and InstanceNumber) are None.
            # Set series_num to the SeriesInstanceUID with dots removed
            pass
            series_num.append(
                int(img.dcm_data.SeriesInstanceUID.replace('.', '')))

        try:
            inst_num.append(int(img.dcm_data.InstanceNumber))
        except TypeError:
            # Set inst_num number to idx
            inst_num.append(idx)

        ref_ind, str_suf = identify_integrated_references(img, img.dcm_data.InstanceNumber)
        reference.append(ref_ind)
        str_suffix.append(str_suf)

        if not first_mrs_dcm_found:
            first_mrs_dcm_found = True
            if fname_out:
                mainStr = fname_out
            elif 'SeriesDescription' in img.dcm_data:
                mainStr = img.dcm_data.SeriesDescription
            elif 'SeriesInstanceUID' in img.dcm_data:
                mainStr = img.dcm_data.SeriesInstanceUID
            else:
                raise missingTagError("Neither 'SeriesDescription' or 'SeriesInstanceUID' tags defined."
                                      " Please specify an output filename using '-f'")

    if len(data_list) == 0:
        print("No valid MRS DICOM files found. Exiting conversion...")
        return [], []

    # If last dimension corresponds to transients but is singleton then remove
    if len(files_in) == 1 and get_dicom_type(img) == 'xb' and not has_transients:
        data_list[0] = data_list[0][..., 0]

    # Keep arrays with different numbers of transients as individual objects.
    # Initialise and then fill it out with the complex arrays.
    data_array = np.empty(len(data_list), dtype=object)
    data_array[:] = data_list
    data_list = data_array
    orientation_list = np.asarray(orientation_list)
    dwelltime_list = np.asarray(dwelltime_list)
    meta_list = np.asarray(meta_list)
    series_num = np.asarray(series_num)
    inst_num = np.asarray(inst_num)
    reference = np.asarray(reference)
    str_suffix = np.asarray(str_suffix)
    files_in = np.asarray(files_in)

    # Sort by series and instance number
    sort_index = np.lexsort((inst_num, series_num))  # Sort by series then inst

    data_list = data_list[sort_index]
    orientation_list = orientation_list[sort_index]
    dwelltime_list = dwelltime_list[sort_index]
    meta_list = meta_list[sort_index]
    series_num = series_num[sort_index]
    inst_num = inst_num[sort_index]
    reference = reference[sort_index]
    str_suffix = str_suffix[sort_index]
    files_in = files_in[sort_index]

    group_ind = []
    for sn in np.unique(series_num):
        for rn in np.unique(reference):
            group_ind.append(list(np.where(np.logical_and(series_num == sn, reference == rn))[0]))

    if verbose:
        print(f'Sorted series numbers: {series_num}')
        print(f'Sorted instance numbers: {inst_num}')
        print(f'Sorted reference index: {reference}')
        print(f'Output groups: {group_ind}')

    nifti_mrs_out, fnames_out = [], []
    for gr in group_ind:
        # If data shape, orientation, dwelltime match then
        # proceed
        def not_equal(lst):
            return lst[:-1] != lst[1:]

        if not_equal([d.shape for d in data_list[gr]])\
                and not_equal([o.Q44.tolist() for o in orientation_list[gr]])\
                and not_equal(dwelltime_list[gr]):
            raise inconsistentDataError('Shape, orientation and dwelltime must match in combined data.')

        fnames_out.append(mainStr + str_suffix[gr[0]])

        dt_used = dwelltime_list[gr[0]]
        or_used = orientation_list[gr[0]]

        # Add original files to nifti meta information.
        meta_used = meta_list[gr[0]]
        meta_used.set_standard_def('OriginalFile', [str(ff) for ff in files_in[gr]])

        # Combine data into 5th dimension if needed
        data_in_gr = data_list[gr]
        if len(data_in_gr) > 1:
            if has_transients:
                # This assumes transients are always the last dimension
                combined_data = np.concatenate(data_in_gr, axis=-1)
            else:
                combined_data = np.stack(data_in_gr, axis=-1)

            if _is_vienna_crt(img):
                print('Vienna CRT')
                combined_data = np.moveaxis(
                    combined_data,
                    (0, 1, 2, 3, 4),
                    (0, 1, 4, 3, 2))
        else:
            combined_data = data_in_gr[0]

        # Special cases and dim tagging
        combined_data, meta_used = special_case_sequences(combined_data, meta_used, img, tag, reference[gr[0]])

        # Create NIFTI MRS object.
        try:
            nifti_mrs_out.append(gen_nifti_mrs_hdr_ext(combined_data, dt_used, meta_used, or_used.Q44, no_conj=True))
        except np.linalg.LinAlgError:
            warnings.warn("""The quaternion passed to NIfTI_MRS was singular.
                           Most likely your slice position is not well defined. I have set it to default.""")
            nifti_mrs_out.append(gen_nifti_mrs_hdr_ext(combined_data, dt_used, meta_used, no_conj=True))

    # If there are any identical names then append an index
    seen = np.unique(fnames_out)
    if seen.size < len(fnames_out):
        seen_count = np.zeros(seen.shape, dtype=int)
        fnames_out_checked = []
        for fn in fnames_out:
            if fn in seen:
                seen_index = seen == fn
                fnames_out_checked.append(fn + f'_{seen_count[seen_index][0]:03}')
                seen_count[seen_index] += 1
            else:
                fnames_out_checked.append(fn)

        return nifti_mrs_out, fnames_out_checked
    else:
        return nifti_mrs_out, fnames_out


def process_siemens_svs(img, verbose):
    """Pass to appropriate function for software version."""
    dicom_type = get_dicom_type(img)
    if dicom_type == 'vx':
        return process_siemens_svs_vx(img, verbose)
    elif dicom_type == 'xa':
        return process_siemens_svs_xa(img, verbose)
    elif dicom_type == 'xb':
        return process_siemens_svs_xb(img, verbose)


def _get_enhanced_dcm_img_orientation_pat(img):
    """Extract the image orientation patient field from an enhanced dicom scan

    :param img: DICOM image object
    :type img: nibabel.nicom.dicomwrappers.SiemensWrapper
    :return: 3x2 Numpy array containing the orientation info
    :rtype: np.ndarray
    """
    dcm_hdrs = img.dcm_data.PerFrameFunctionalGroupsSequence[0]
    dcm_hdrs1 = img.dcm_data.SharedFunctionalGroupsSequence[0]
    # 1) Extract dicom parameters
    try:
        return np.array(dcm_hdrs.PlaneOrientationSequence[0].ImageOrientationPatient).reshape(2, 3)
    except AttributeError:
        # For VB19 data formatted as MRSpectroscopyStorage this seems to be different to
        # the XA data I've seen. But this could also be a sequence specific thing!
        return np.array(dcm_hdrs1.PlaneOrientationSequence[0].ImageOrientationPatient).reshape(2, 3)


def process_siemens_svs_xb(img, verbose):
    """Process Siemens DICOM SVS data acquired on a NumarisX system."""
    specData = np.frombuffer(img.dcm_data[('5600', '0020')].value, dtype=np.single)
    # It appears the phase convention is reversed in the NumarisX systems.
    specDataCmplx = specData[0::2] - 1j * specData[1::2]
    # Reshape the complex data to FID x transients
    # TODO change this to default to 1 transient and everything as num_points with a warning
    # also consider printing what was detected as these vars
    num_points = getattr(img.dcm_data, "DataPointColumns", None)
    num_transients = getattr(img.dcm_data, "NumberOfFrames", None)
    if num_points is None:
        spec_fov_geom = img.dcm_data.SharedFunctionalGroupsSequence[0].MRSpectroscopyFOVGeometrySequence[0]
        num_points = getattr(spec_fov_geom, "SpectroscopyAcquisitionDataColumns", None)
    if num_points is None or num_transients is None:
        raise missingTagError("'DataPointColumns' or 'NumberOfFrames' tags not defined."
                              " Please check the DICOM file.")

    num_points = int(num_points)
    num_transients = int(num_transients)
    specDataCmplx = specDataCmplx.reshape(num_transients, num_points).T

    dcm_hdrs = img.dcm_data.PerFrameFunctionalGroupsSequence[0]
    dcm_hdrs1 = img.dcm_data.SharedFunctionalGroupsSequence[0]
    # 1) Extract dicom parameters
    imageOrientationPatient = _get_enhanced_dcm_img_orientation_pat(img)
    imagePositionPatient = dcm_hdrs.PlanePositionSequence[0].ImagePositionPatient

    # The first two elements could easily be the reverse of this.
    xyzMM = np.array([float(dcm_hdrs1.PixelMeasuresSequence[0].PixelSpacing[0]),
                      float(dcm_hdrs1.PixelMeasuresSequence[0].PixelSpacing[1]),
                      float(dcm_hdrs1.PixelMeasuresSequence[0].SliceThickness)])

    currNiftiOrientation = dcm_to_nifti_orientation(imageOrientationPatient,
                                                    imagePositionPatient,
                                                    xyzMM,
                                                    (1, 1, 1),
                                                    verbose=verbose)
    dwelltime = 1 / img.dcm_data.SpectralWidth
    # Use the same method to extract the metadata as for XA
    meta = extractDicomMetadata_xa(img)

    return specDataCmplx, currNiftiOrientation, dwelltime, meta


def process_siemens_svs_xa(img, verbose):
    """Process Siemens DICOM SVS data acquired on a NumarisX system."""
    specData = np.frombuffer(img.dcm_data[('5600', '0020')].value, dtype=np.single)
    # It appears the phase convention is reversed in the NumarisX systems.
    specDataCmplx = specData[0::2] - 1j * specData[1::2]

    dcm_hdrs = img.dcm_data.PerFrameFunctionalGroupsSequence[0]
    dcm_hdrs1 = img.dcm_data.SharedFunctionalGroupsSequence[0]
    # 1) Extract dicom parameters
    imageOrientationPatient = _get_enhanced_dcm_img_orientation_pat(img)
    imagePositionPatient = dcm_hdrs.PlanePositionSequence[0].ImagePositionPatient

    # The first two elements could easily be the reverse of this.
    xyzMM = np.array([float(dcm_hdrs1.PixelMeasuresSequence[0].PixelSpacing[0]),
                      float(dcm_hdrs1.PixelMeasuresSequence[0].PixelSpacing[1]),
                      float(dcm_hdrs1.PixelMeasuresSequence[0].SliceThickness)])

    currNiftiOrientation = dcm_to_nifti_orientation(imageOrientationPatient,
                                                    imagePositionPatient,
                                                    xyzMM,
                                                    (1, 1, 1),
                                                    verbose=verbose)
    dwelltime = 1 / img.dcm_data.SpectralWidth
    meta = extractDicomMetadata_xa(img)

    return specDataCmplx, currNiftiOrientation, dwelltime, meta


def process_siemens_svs_vx(img, verbose):
    """Process Siemens DICOM SVS data acquired on a Numaris4 Vx system."""

    specData = np.frombuffer(img.dcm_data[('7fe1', '1010')].value, dtype=np.single)
    specDataCmplx = specData[0::2] + 1j * specData[1::2]

    # 1) Extract dicom parameters
    imageOrientationPatient = np.array(img.csa_header['tags']['ImageOrientationPatient']['items']).reshape(2, 3)
    # VoiPosition - this does not have the FOV shift that imagePositionPatient has
    imagePositionPatient = img.csa_header['tags']['VoiPosition']['items']
    # only for 'syngo MR E12' software version, extract the VoiPosition from the ASCCONV block
    if _get_software_version(img.dcm_data).lower() == 'syngo mr e12':
        imagePositionPatient = (_voi_position_from_ascconv(img.dcm_data, verbose) or imagePositionPatient)
    xyzMM = np.array([img.csa_header['tags']['VoiPhaseFoV']['items'][0],
                      img.csa_header['tags']['VoiReadoutFoV']['items'][0],
                      img.csa_header['tags']['VoiThickness']['items'][0]])

    currNiftiOrientation = dcm_to_nifti_orientation(imageOrientationPatient,
                                                    imagePositionPatient,
                                                    xyzMM,
                                                    (1, 1, 1),
                                                    verbose=verbose)
    dwelltime = img.csa_header['tags']['RealDwellTime']['items'][0] * 1E-9
    meta = extractDicomMetadata_vx(img)

    return specDataCmplx, currNiftiOrientation, dwelltime, meta


def process_siemens_csi(img, verbose):
    """Pass to appropriate CSI function for software version."""
    dicom_type = get_dicom_type(img)
    if dicom_type == 'vx':
        return process_siemens_csi_vx(img, verbose)
    elif dicom_type in ('xa', 'xb'):
        return process_siemens_csi_xa(img, verbose)
    else:
        raise CSINotHandledError(f'CSI data from software version {dicom_type} is currently'
                                 ' not handled for the Siemens DICOM format. Please contact'
                                 ' the developers if you have examples of this type of data.')


def process_siemens_csi_xa(img, verbose):
    """Process Siemens DICOM CSI data acquired on a NumarisX system or Numaris4 Vx using enhanced DCM export"""

    warnings.warn(
        'The orientation of CSI stored in enhanced DICOM remains weakly tested.'
        'Please provide more test data.')

    specData = np.frombuffer(img.dcm_data[('5600', '0020')].value, dtype=np.single)
    # It appears the phase convention is reversed in the NumarisX systems.
    specDataCmplx = specData[0::2] - 1j * specData[1::2]

    # The data in img.dcm_data.SharedFunctionalGroupsSequence[0].MRSpectroscopyFOVGeometrySequence[0]
    # is the uninterpolated (lower) resolution that doesn't match the data size
    rows = img.dcm_data.Rows
    cols = img.dcm_data.Columns
    slices = int(img.dcm_data.NumberOfFrames)
    spectral_points = img.dcm_data.DataPointColumns

    specDataCmplx = specDataCmplx.reshape((slices, rows, cols, spectral_points))
    specDataCmplx = np.moveaxis(specDataCmplx, (0, 1, 2), (2, 1, 0))

    dcm_hdrs = img.dcm_data.PerFrameFunctionalGroupsSequence[0]
    dcm_hdrs1 = img.dcm_data.SharedFunctionalGroupsSequence[0]

    # 1) Extract dicom parameters
    imageOrientationPatient = _get_enhanced_dcm_img_orientation_pat(img)
    # VoiPosition - this does not have the FOV shift that imagePositionPatient has
    imagePositionPatient = dcm_hdrs.PlanePositionSequence[0].ImagePositionPatient

    # The first two elements could easily be the reverse of this.
    xyzMM = np.array([float(dcm_hdrs1.PixelMeasuresSequence[0].PixelSpacing[0]),
                      float(dcm_hdrs1.PixelMeasuresSequence[0].PixelSpacing[1]),
                      float(dcm_hdrs1.PixelMeasuresSequence[0].SliceThickness)])

    # Note that half_shift = False. This is the opposite as for classic/original DCM.
    # THIS NEEDS TESTING AND DOCUMENTING. For an explanation of original shift see spec2nii/notes/siemens.md
    currNiftiOrientation = dcm_to_nifti_orientation(imageOrientationPatient,
                                                    imagePositionPatient,
                                                    xyzMM,
                                                    specDataCmplx.shape[:3],
                                                    half_shift=False,
                                                    verbose=verbose)

    dwelltime = 1 / img.dcm_data.SpectralWidth
    meta = extractDicomMetadata_xa(img)

    # Look for a VOI in the data
    meta = _detect_and_fill_voi_enh(img, meta)

    return specDataCmplx, currNiftiOrientation, dwelltime, meta


def process_siemens_csi_vx(img, verbose):
    """Process Siemens DICOM CSI data acquired on a Numaris4 Vx system."""
    specData = np.frombuffer(img.dcm_data[('7fe1', '1010')].value, dtype=np.single)
    specDataCmplx = specData[0::2] + 1j * specData[1::2]

    rows = img.csa_header['tags']['Rows']['items'][0]
    cols = img.csa_header['tags']['Columns']['items'][0]
    slices = img.csa_header['tags']['NumberOfFrames']['items'][0]
    spectral_points = img.csa_header['tags']['DataPointColumns']['items'][0]

    # I think the above is sufficient, but might need to access more specific Siemens specific parameters
    # In that case I could use the following use the full MrPhoenixProtocol sSpecPara parameters
    # fullcsa = csar.get_csa_header(img.dcm_data, csa_type='series')
    # xprot = parse_buffer(fullcsa['tags']['MrPhoenixProtocol']['items'][0])

    # rows = int(xprot[('sSpecPara', 'lFinalMatrixSizePhase')])
    # cols = int(xprot[('sSpecPara', 'lFinalMatrixSizeRead')])
    # slices = int(xprot[('sSpecPara', 'lFinalMatrixSizeSlice')])
    # spectral_points = int(xprot[('sSpecPara', 'lVectorSize')])

    if _is_vienna_crt(img):
        specDataCmplx = specDataCmplx.reshape((1, rows, cols, spectral_points))
    else:
        specDataCmplx = specDataCmplx.reshape((slices, rows, cols, spectral_points))
    specDataCmplx = np.moveaxis(specDataCmplx, (0, 1, 2), (2, 1, 0))

    # 1) Extract dicom parameters
    imageOrientationPatient = np.array(img.csa_header['tags']['ImageOrientationPatient']['items']).reshape(2, 3)
    imagePositionPatient = np.array(img.csa_header['tags']['ImagePositionPatient']['items'])
    xyzMM = np.array([img.csa_header['tags']['PixelSpacing']['items'][0],
                      img.csa_header['tags']['PixelSpacing']['items'][1],
                      img.csa_header['tags']['SliceThickness']['items'][0]])

    # Note that half_shift = True. For an explanation see spec2nii/notes/siemens.md
    currNiftiOrientation = dcm_to_nifti_orientation(imageOrientationPatient,
                                                    imagePositionPatient,
                                                    xyzMM,
                                                    specDataCmplx.shape[:3],
                                                    half_shift=True,
                                                    verbose=verbose)

    dwelltime = img.csa_header['tags']['RealDwellTime']['items'][0] * 1E-9
    meta = extractDicomMetadata_vx(img)

    # Look for a VOI in the data
    meta = _detect_and_fill_voi(img, meta)

    return specDataCmplx, currNiftiOrientation, dwelltime, meta


def _voi_position_from_ascconv(dcm_data, verbose):
    if verbose:
        print('Reading VOI position from ASCCONV block.')
    for tag in [(0x0029, 0x1020), (0x0029, 0x1120)]:
        if tag in dcm_data:
            raw = dcm_data[tag].value
            text = raw.decode('latin-1', errors='replace') if isinstance(raw, bytes) else str(raw)
            keys = ('sSpecPara.sVoI.sPosition.dSag',
                    'sSpecPara.sVoI.sPosition.dCor',
                    'sSpecPara.sVoI.sPosition.dTra')
            vals = []
            for key in keys:
                m = re.search(rf'{re.escape(key)}\s*=\s*(\S+)', text)
                if m is None:
                    break
                vals.append(float(m.group(1)))
            if len(vals) == 3:
                return vals
    return None


def _detect_and_fill_voi(img, meta):
    """Look for a VOI volume in the headers of a CSI scan. If present populate the VOI header field.

    :param img: Nibable DICOM image object
    :type img: SiemensWrapper
    :param meta: Existing NIfTI-MRS meta object
    :type meta: hdr_ext
    :return: Modified meta hdr_ext object
    :rtype: hdr_ext
    """
    imageOrientationPatient = np.array(img.csa_header['tags']['ImageOrientationPatient']['items']).reshape(2, 3)
    # VoiPosition - this does not have the FOV shift that imagePositionPatient has
    imagePositionPatient = img.csa_header['tags']['VoiPosition']['items']
    # only for 'syngo MR E12' software version, extract the VoiPosition from the ASCCONV block
    if _get_software_version(img.dcm_data).lower() == 'syngo mr e12':
        print("Software version 'Syngo MR E12' detected: CSI VOI position read from CSA header."
              " If it should be read from the ASCCONV block instead, please contact the developers.")
        # imagePositionPatient = (_voi_position_from_ascconv(img.dcm_data) or imagePositionPatient)
    xyzMM = np.array([img.csa_header['tags']['VoiPhaseFoV']['items'][0],
                      img.csa_header['tags']['VoiReadoutFoV']['items'][0],
                      img.csa_header['tags']['VoiThickness']['items'][0]])

    voiNiftiOrientation = dcm_to_nifti_orientation(imageOrientationPatient,
                                                   imagePositionPatient,
                                                   xyzMM,
                                                   (1, 1, 1))

    meta.set_standard_def('VOI', voiNiftiOrientation.Q44.tolist())

    return meta


def _detect_and_fill_voi_enh(img, meta):
    """Look for a VOI volume in the headers of a CSI scan stored in enhanced dicom.
    If present populate the VOI header field.

    :param img: Nibable DICOM image object
    :type img: SiemensWrapper
    :param meta: Existing NIfTI-MRS meta object
    :type meta: hdr_ext
    :return: Modified meta hdr_ext object
    :rtype: hdr_ext
    """

    imageOrientationPatient = _get_enhanced_dcm_img_orientation_pat(img)

    try:
        # VoiPosition - this does not have the FOV shift that imagePositionPatient has
        vol_loc_seq = img.dcm_data.VolumeLocalizationSequence
    except AttributeError:
        # If VolumeLocalizationSequence doesn't exist return unmodifed meta
        # It's possible we might be able to inspect
        # img.dcm_data.VolumeLocalizationTechnique as a flag
        return meta
    imagePositionPatient = vol_loc_seq[0].MidSlabPosition

    # This order needs validating!!
    xyzMM = np.array([vol_loc_seq[1].SlabThickness,
                      vol_loc_seq[2].SlabThickness,
                      vol_loc_seq[0].SlabThickness])

    voiNiftiOrientation = dcm_to_nifti_orientation(imageOrientationPatient,
                                                   imagePositionPatient,
                                                   xyzMM,
                                                   (1, 1, 1))

    meta.set_standard_def('VOI', voiNiftiOrientation.Q44.tolist())

    return meta


def extractDicomMetadata_xa(dcmdata):
    """ Extract information from the nibabel DICOM object to insert into the json header ext.
    For Numarix X systems

    Args:
        dcmdata: nibabel.nicom image object
    Returns:
        obj (hdr_ext): NIfTI MRS hdr ext object.
    """

    dcm_hdrs1 = dcmdata.dcm_data.SharedFunctionalGroupsSequence[0]

    # Extract required metadata and create hdr_ext object
    obj = Hdr_Ext(
        dcmdata.dcm_data.TransmitterFrequency,
        dcmdata.dcm_data.ResonantNucleus)

    # Standard defined metadata
    def set_standard_def(nifti_mrs_key, location, key, cast=None):
        try:
            if cast is not None:
                obj.set_standard_def(nifti_mrs_key, cast(getattr(location, key)))
            else:
                obj.set_standard_def(nifti_mrs_key, getattr(location, key))
        except AttributeError:
            pass

    # # 5.1 MRS specific Tags
    # 'EchoTime'
    obj.set_standard_def('EchoTime', float(dcm_hdrs1.MREchoSequence[0].EffectiveEchoTime * 1E-3))
    # 'RepetitionTime'
    obj.set_standard_def(
        'RepetitionTime',
        float(dcm_hdrs1.MRTimingAndRelatedParametersSequence[0].RepetitionTime) / 1E3)
    # 'InversionTime'
    # 'MixingTime'
    # 'ExcitationFlipAngle'
    obj.set_standard_def(
        'ExcitationFlipAngle',
        float(dcm_hdrs1.MRTimingAndRelatedParametersSequence[0].FlipAngle))
    # 'TxOffset'
    # 'VOI'
    # 'WaterSuppressed'
    # 'WaterSuppressionType'
    # 'SequenceTriggered'

    # # 5.2 Scanner information
    # 'Manufacturer'
    set_standard_def('Manufacturer', dcmdata.dcm_data, 'Manufacturer')
    # 'ManufacturersModelName'
    set_standard_def('ManufacturersModelName', dcmdata.dcm_data, 'ManufacturerModelName')
    # 'DeviceSerialNumber'
    set_standard_def('DeviceSerialNumber', dcmdata.dcm_data, 'DeviceSerialNumber', cast=str)
    # 'SoftwareVersions'
    set_standard_def('SoftwareVersions', dcmdata.dcm_data, 'SoftwareVersions')
    # 'InstitutionName'
    set_standard_def('InstitutionName', dcmdata.dcm_data, 'InstitutionName')
    # 'InstitutionAddress'
    set_standard_def('InstitutionAddress', dcmdata.dcm_data, 'InstitutionAddress')
    # 'TxCoil'
    obj.set_standard_def(
        'TxCoil',
        dcm_hdrs1.MRTransmitCoilSequence[0].TransmitCoilName)
    # 'RxCoil'
    obj.set_standard_def(
        'RxCoil',
        dcm_hdrs1.MRReceiveCoilSequence[0].ReceiveCoilName)

    # # 5.3 Sequence information
    # 'SequenceName'
    set_standard_def('SequenceName', dcmdata.dcm_data, 'PulseSequenceName')
    # 'ProtocolName'
    set_standard_def('ProtocolName', dcmdata.dcm_data, 'ProtocolName')
    # # 5.4 Sequence information
    # 'PatientPosition'
    set_standard_def('PatientPosition', dcmdata.dcm_data, 'PatientPosition')
    # 'PatientName' (note this is missing on anonymised data
    # per https://github.com/wtclarke/mrs_nifti_standard/blob/master/specification.MD)
    if hasattr(dcmdata.dcm_data, 'PatientName'):
        set_standard_def('PatientName', dcmdata.dcm_data.PatientName, 'family_name')
    # 'PatientID'
    set_standard_def('PatientID', dcmdata.dcm_data, 'PatientID')
    # 'PatientWeight'
    set_standard_def('PatientWeight', dcmdata.dcm_data, 'PatientWeight', cast=float)
    # 'PatientDoB'
    set_standard_def('PatientDoB', dcmdata.dcm_data, 'PatientBirthDate')
    # 'PatientSex'
    set_standard_def('PatientSex', dcmdata.dcm_data, 'PatientSex')

    # # 5.5 Provenance and conversion metadata
    obj.set_standard_def('ConversionMethod', f'spec2nii v{spec2nii_ver}')
    # 'ConversionTime'
    conversion_time = datetime.now().isoformat(sep='T', timespec='milliseconds')
    obj.set_standard_def('ConversionTime', conversion_time)

    # 'OriginalFile'
    # Set elsewhere

    # # 5.6 Spatial information
    # 'kSpace'
    obj.set_standard_def('kSpace', [False, False, False])

    return obj


def extractDicomMetadata_vx(dcmdata):
    """ Extract information from the nibabel DICOM object to insert into the json header ext.

    Args:
        dcmdata: nibabel.nicom image object
    Returns:
        obj (hdr_ext): NIfTI MRS hdr ext object.
    """

    # Extract required metadata and create hdr_ext object
    obj = Hdr_Ext(
        dcmdata.csa_header['tags']['ImagingFrequency']['items'][0],
        dcmdata.csa_header['tags']['ImagedNucleus']['items'][0])

    # Standard defined metadata
    def set_standard_def(nifti_mrs_key, location, key, cast=None):
        try:
            if cast is not None:
                obj.set_standard_def(nifti_mrs_key, cast(getattr(location, key)))
            else:
                obj.set_standard_def(nifti_mrs_key, getattr(location, key))
        except AttributeError:
            pass

    # # 5.1 MRS specific Tags
    # 'EchoTime' - requires substantial extraction from the full protocol in case there are multiple
    # sub-values, e.g. summing the three TEs of a sLAASER sequence together.
    fullcsa = csar.get_csa_header(dcmdata.dcm_data, csa_type='series')
    xprot = parse_buffer(fullcsa['tags']['MrPhoenixProtocol']['items'][0])
    te_sum = 0
    for teDx in range(128):
        try:
            te_sum += xprot[('alTE', str(teDx))]
        except KeyError:
            break
    obj.set_standard_def('EchoTime', float(te_sum * 1E-6))
    # Original
    # obj.set_standard_def('EchoTime', float(dcmdata.csa_header['tags']['EchoTime']['items'][0] * 1E-3))

    # 'RepetitionTime'
    obj.set_standard_def('RepetitionTime', float(dcmdata.csa_header['tags']['RepetitionTime']['items'][0] / 1E3))
    # 'InversionTime'
    if dcmdata.csa_header['tags']['InversionTime']['n_items'] > 0:
        obj.set_standard_def('InversionTime', float(dcmdata.csa_header['tags']['InversionTime']['items'][0]))
    # 'MixingTime'
    # 'ExcitationFlipAngle'
    obj.set_standard_def('ExcitationFlipAngle', float(dcmdata.csa_header['tags']['FlipAngle']['items'][0]))
    # 'TxOffset'
    # 'VOI'
    # 'WaterSuppressed'
    # 'WaterSuppressionType'
    # 'SequenceTriggered'
    # # 5.2 Scanner information
    # 'Manufacturer'
    set_standard_def('Manufacturer', dcmdata.dcm_data, 'Manufacturer')
    # 'ManufacturersModelName'
    set_standard_def('ManufacturersModelName', dcmdata.dcm_data, 'ManufacturerModelName')
    # 'DeviceSerialNumber'
    set_standard_def('DeviceSerialNumber', dcmdata.dcm_data, 'DeviceSerialNumber', cast=str)
    # 'SoftwareVersions'
    set_standard_def('SoftwareVersions', dcmdata.dcm_data, 'SoftwareVersions')
    # 'InstitutionName'
    set_standard_def('InstitutionName', dcmdata.dcm_data, 'InstitutionName')
    # 'InstitutionAddress'
    set_standard_def('InstitutionAddress', dcmdata.dcm_data, 'InstitutionAddress')
    # 'TxCoil'
    obj.set_standard_def(
        'TxCoil',
        dcmdata.csa_header['tags']['TransmittingCoil']['items'][0])
    # 'RxCoil'
    if len(dcmdata.csa_header['tags']['ReceivingCoil']['items']) > 0:
        obj.set_standard_def('RxCoil',
                             dcmdata.csa_header['tags']['ReceivingCoil']['items'][0])
    else:
        obj.set_standard_def('RxCoil',
                             dcmdata.csa_header['tags']['ImaCoilString']['items'][0])
    # # 5.3 Sequence information
    # 'SequenceName'
    obj.set_standard_def('SequenceName', dcmdata.csa_header['tags']['SequenceName']['items'][0])
    # 'ProtocolName'
    set_standard_def('ProtocolName', dcmdata.dcm_data, 'ProtocolName')
    # # 5.4 Sequence information
    # 'PatientPosition'
    set_standard_def('PatientPosition', dcmdata.dcm_data, 'PatientPosition')
    # 'PatientName'
    if hasattr(dcmdata.dcm_data, 'PatientName'):
        set_standard_def('PatientName', dcmdata.dcm_data.PatientName, 'family_name')
    # 'PatientID'
    # 'PatientWeight'
    set_standard_def('PatientWeight', dcmdata.dcm_data, 'PatientWeight', cast=float)
    # 'PatientDoB'
    set_standard_def('PatientDoB', dcmdata.dcm_data, 'PatientBirthDate')
    # 'PatientSex'
    set_standard_def('PatientSex', dcmdata.dcm_data, 'PatientSex')
    # # 5.5 Provenance and conversion metadata
    obj.set_standard_def('ConversionMethod', f'spec2nii v{spec2nii_ver}')
    # 'ConversionTime'
    conversion_time = datetime.now().isoformat(sep='T', timespec='milliseconds')
    obj.set_standard_def('ConversionTime', conversion_time)
    # 'OriginalFile'
    # Set elsewhere
    # # 5.6 Spatial information
    # 'kSpace'
    obj.set_standard_def('kSpace', [False, False, False])

    # Some additional sequence information
    obj.set_user_def(key='PulseSequenceFile',
                     value=dcmdata.csa_header['tags']['SequenceName']['items'][0],
                     doc='Sequence binary path.')
    # obj.set_user_def(key='IceProgramFile',
    #                  value=mapVBVDHdr['Meas'][('tICEProgramName')],
    #                  doc='Reconstruction binary path.')

    return obj


def identify_integrated_references(img, inst_num):
    '''Heuristics for identifying integrated reference scans in known sequences.
    Sequences handled:
        - CMRR svs_slaserVOI_dkd(2)
        - dkd_svs_(m)slaser_msspnav

    :param img: nibable dicom image

    :return: Ref scan index 0 = not reference scan, higher integer splits into groups.
    :return: name suffix
    '''

    if get_dicom_type(img) in ('xa', 'xb'):
        return 0, ''

    fullcsa = csar.get_csa_header(img.dcm_data, csa_type='series')
    xprot = parse_buffer(fullcsa['tags']['MrPhoenixProtocol']['items'][0])

    # Handle CMRR DKD sequence
    # https://www.cmrr.umn.edu/spectro/
    # SEMI-LASER (MRM 2011, NMB 2019) Release 2016-12
    # Three cases as explained by DKD.
    '''
    dkd_slaserVOI_dkd
        ScanMode = 8
        (NOTE DKD originally said 2, but from testing the sLASER_VE11C_Sept2016 version 8 is the only option
        xprot[('sSpecPara', 'lAutoRefScanMode')] = 1 when set to 'off' and 8 when set to 'on')
            4 water ref at start and 4 at the end where the first 2 water ref in
            each are acquired with VAPOR RF off but OVS on while last 2 ref are with VAPOR and OVS completely off.

    dkd_slaserVOI_dkd2
        ScanMode =8
            does the same as ScanMode =8 above

        ScanMode =2 with ScanNo=2
            this means 2 water ref at start and 2 at end;
            this acq is done with VAPOR and OVS RF off, but all gradients still ON.
    '''
    seq_file_name = xprot[('tSequenceFileName',)].strip('"').lower()
    if (re.search(r'svs_slaser(voi)?_dkd2$', seq_file_name)
            and xprot[('sSpecPara', 'lAutoRefScanMode')] == 8.0)\
            or (re.search(r'svs_slaser(voi)?_dkd$', seq_file_name)
                and xprot[('sSpecPara', 'lAutoRefScanMode')] == 8.0):
        num_ref = int(xprot[('sSpecPara', 'lAutoRefScanNo')])
        num_dyn = int(xprot[('lAverages',)])
        total_dyn = num_dyn + (num_ref * 4)
        if inst_num <= num_ref:
            # First ecc calibration references
            return 1, '_rf_off'
        elif inst_num <= (num_ref * 2):
            # First quantitation calibration references
            return 2, '_rf_grads_ovs_off'
        elif (total_dyn - (2 * num_ref)) < inst_num <= (total_dyn - num_ref):
            # Second ecc calibration references
            return 1, '_rf_off'
        elif (total_dyn - num_ref) < inst_num <= total_dyn:
            # Second quantitation calibration references
            return 2, '_rf_grads_ovs_off'
        else:
            return 0, ''
    elif (re.search(r'svs_slaser(voi)?_dkd2', seq_file_name)
            and xprot[('sSpecPara', 'lAutoRefScanMode')] == 2.0):
        num_ref = int(xprot[('sSpecPara', 'lAutoRefScanNo')])
        num_dyn = int(xprot[('lAverages',)])
        total_dyn = num_dyn + (num_ref * 2)
        if inst_num < num_ref:
            # First WS and OVS RF off
            return 1, '_vapor_ovs_rfoff'
        elif inst_num >= (total_dyn - num_ref):
            # SecondWS and OVS RF off
            return 1, '_vapor_ovs_rfoff'
        else:
            return 0, ''
    elif (re.search(r'dkd_svs_mslaser_msspnav$', seq_file_name)
            and xprot[('sSpecPara', 'lAutoRefScanMode')] == 8.0):
        num_ref = int(xprot[('sSpecPara', 'lAutoRefScanNo')])
        num_dyn = int(xprot[('lAverages',)])
        if True:
            # This True should be replaced with the flag to control MEGA
            total_dyn = num_dyn * 2 + (num_ref * 4)
        else:
            total_dyn = num_dyn + (num_ref * 4)

        # Note instance number indexes from 1
        if inst_num <= num_ref:
            # print(f'case 1: {inst_num} <= {num_ref}')
            # Start references
            return 1, '_ws_ovs_off'
        elif (inst_num > (num_dyn + num_ref)) and (inst_num < (num_dyn + num_ref * 4)):
            # print(f'case 2: {inst_num}')
            # Empty scans, all zeros
            return 2, '_empty_data'
        elif inst_num > (total_dyn - num_ref):
            # print(f'case 1: {inst_num} > {(total_dyn - num_ref)}')
            # End references
            return 1, '_ws_ovs_off'
        else:
            # print(f'no case: {inst_num}')
            return 0, ''
    elif re.search(r'dkd_svs_slaser_moconav$', seq_file_name)\
            and xprot[('sSpecPara', 'lAutoRefScanMode')] == 8.0:
        num_ref = int(xprot[('sSpecPara', 'lAutoRefScanNo')])
        num_dyn = int(xprot[('lAverages',)])
        total_dyn = num_dyn + (num_ref * 2)
        if inst_num < num_ref:
            # First WS
            return 1, '_wref'
        elif inst_num >= (total_dyn - num_ref):
            # Second WS
            return 1, '_wref'
        else:
            return 0, ''
    else:
        return 0, ''


def special_case_sequences(combined_data, meta_used, img, tag, ref_status):

    fullcsa = csar.get_csa_header(img.dcm_data, csa_type='series')
    if fullcsa is not None:
        xprot = parse_buffer(fullcsa['tags']['MrPhoenixProtocol']['items'][0])
        seq_file_name = xprot[('tSequenceFileName',)].strip('"').lower()
    else:
        seq_file_name = ''

    if re.search(r'dkd_svs_mslaser_(msspnav|moconav)$', seq_file_name)\
            and ref_status == 0:
        '''
        The dkd_svs_mslaser_msspnav sequence
        This sequence contains both MEGA j-difference editing and metabolite cycling
        This should probably also check the editing flag status on the special card
        '''
        combined_data = np.reshape(
            combined_data,
            combined_data.shape[:4] + (2, -1, 2,)
        )
        meta_used.set_dim_info(0, 'DIM_EDIT')
        meta_used.set_dim_info(2, 'DIM_METCYCLE')
        meta_used.set_dim_info(1, 'DIM_DYN')

    elif re.search(r'dkd_svs_slaser_(msspnav|moconav)$', seq_file_name)\
            and ref_status == 0:
        '''
        The dkd_svs_slaser_moconav sequence
        This sequence contains metabolite cycling
        '''
        combined_data = np.reshape(
            combined_data,
            combined_data.shape[:4] + (-1, 2,)
        )
        meta_used.set_dim_info(1, 'DIM_METCYCLE')
        meta_used.set_dim_info(0, 'DIM_DYN')
    else:
        # Add dimension information (if not None for default)
        if tag:
            meta_used.set_dim_info(0, tag)
    return combined_data, meta_used
