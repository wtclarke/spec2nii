'''Tests for Siemens twix format conversion.

Copyright William Clarke, University of Oxford 2021
Subject to the BSD 3-Clause License.
'''

import subprocess
from pathlib import Path
import json

import numpy as np
import pytest
from mapvbvd import mapVBVD

from spec2nii.Siemens.twixfunctions import ExperimentalConversionError, check_twix_version
from .io_for_tests import read_nifti_mrs

# Data paths
siemens_path = Path(__file__).parent / 'spec2nii_test_data' / 'Siemens'
vb_path = siemens_path / 'VBData' / 'Twix/meas_MID151_svs_se_C_T15_S10_10_FID108741.dat'
ve_path = siemens_path / 'VEData' / 'Twix/meas_MID00240_FID62745_svs_se_c_t15_s10_R10.dat'
xa20_path = siemens_path / 'XAData' / 'XA20/twix/meas_MID00027_FID07653_svs_se_30_WS_on.dat'
xa30_path = siemens_path / 'XAData' / 'XA30/meas_MID00479_FID106847_svs_se_135sws.dat'
xb10_prod = siemens_path / 'XBData' / 'XB10/TWIX/svs_se_30.dat'
xb10_eja = siemens_path / 'XBData' / 'XB10/TWIX/eja_svs_mpress_GSH120.dat'
xb10_31p_fid_path = siemens_path / 'XBData' / 'XB10/TWIX/meas_MID00122_FID02243_qa_fid_31P.dat'
ve_fid = siemens_path / 'fid' / 'meas_MID00070_FID27084_fid_13C_360dyn_hyper_TR1000.dat'

# Special cased data
hercules_ve = siemens_path / 'HERCULES' / 'Siemens_TIEMO_HERC.dat'
hercules_xa30 = siemens_path / 'HERCULES' / 'meas_MID02595_FID60346_HERC.dat'
hermes_xa50 = siemens_path / 'XAData' / 'XA50' / 'smm_svs_herc_v2_hermes.dat'
isthmus_update = siemens_path / 'hyper_isthmus' / 'meas_MID00034_FID65022_smm_svs_isthmus_gls_scnh.dat'
xb10_dkd = siemens_path / 'XBData' / 'XB10/TWIX/meas_MID00136_FID10276_sLASER_WS128.dat'


def _twix_header_with_version(path, software_version):
    twix_obj = mapVBVD(path)
    if isinstance(twix_obj, list):
        twix_obj = twix_obj[0]
    twix_obj.hdr['Dicom']['SoftwareVersions'] = software_version
    return twix_obj.hdr


def test_VB(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 'vb',
                           '-o', tmp_path,
                           '-j', str(vb_path)])

    img_t = read_nifti_mrs(tmp_path / 'vb.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())
    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 2 * img_t.header['pixdim'][4]

    assert img_t.shape == (1, 1, 1, 1056, 32, 2)
    assert np.iscomplexobj(img_t.dataobj)

    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_DYN'


def test_VE(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 've',
                           '-o', tmp_path,
                           '-j', str(ve_path)])

    img_t = read_nifti_mrs(tmp_path / 've.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 1056, 32, 16)
    assert np.iscomplexobj(img_t.dataobj)

    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 4 * img_t.header['pixdim'][4]


def test_XA20(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 'xa20',
                           '-o', tmp_path,
                           '-j', str(xa20_path)])

    img_t = read_nifti_mrs(tmp_path / 'xa20.nii.gz')
    img_ref = read_nifti_mrs(tmp_path / 'xa20_ref.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 2080, 42, 80)
    assert np.iscomplexobj(img_t.dataobj)
    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0

    hdr_ext_codes = img_ref.header.extensions.get_codes()
    hdr_ext = json.loads(img_ref.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_ref.shape == (1, 1, 1, 2080, 42)
    assert np.iscomplexobj(img_ref.dataobj)
    assert hdr_ext['dim_5'] == 'DIM_COIL'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0


def test_XA30(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 'xa30',
                           '-o', tmp_path,
                           '-j', str(xa30_path)])

    img_t = read_nifti_mrs(tmp_path / 'xa30.nii.gz')
    img_ref = read_nifti_mrs(tmp_path / 'xa30_ref.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 4096, 44, 16)
    assert np.iscomplexobj(img_t.dataobj)
    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0

    hdr_ext_codes = img_ref.header.extensions.get_codes()
    hdr_ext = json.loads(img_ref.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_ref.shape == (1, 1, 1, 4096, 44)
    assert np.iscomplexobj(img_ref.dataobj)
    assert hdr_ext['dim_5'] == 'DIM_COIL'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0


def test_XB10_prod(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 'xb10',
                           '-o', tmp_path,
                           '-j', str(xb10_prod)])

    img_t = read_nifti_mrs(tmp_path / 'xb10.nii.gz')
    img_ref = read_nifti_mrs(tmp_path / 'xb10_ref.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 2080, 16, 3)
    assert np.iscomplexobj(img_t.dataobj)
    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0

    hdr_ext_codes = img_ref.header.extensions.get_codes()
    hdr_ext = json.loads(img_ref.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_ref.shape == (1, 1, 1, 2080, 16)
    assert np.iscomplexobj(img_ref.dataobj)
    assert hdr_ext['dim_5'] == 'DIM_COIL'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0


def test_XB10_eja(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 'xb10',
                           '-o', tmp_path,
                           '-j', str(xb10_eja)])

    img_t = read_nifti_mrs(tmp_path / 'xb10.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 4192, 16, 2, 32)
    assert np.iscomplexobj(img_t.dataobj)
    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_EDIT'
    assert hdr_ext['dim_7'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 74 * img_t.header['pixdim'][4]


def test_XB10_dkd(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 'xb10',
                           '-o', tmp_path,
                           '-j', str(xb10_dkd)])

    img_t = read_nifti_mrs(tmp_path / 'xb10.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 4096, 16, 128)
    assert np.iscomplexobj(img_t.dataobj)
    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0

    img_t = read_nifti_mrs(tmp_path / 'xb10_rf_off.nii.gz')
    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 4096, 16, 4)
    assert np.iscomplexobj(img_t.dataobj)
    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0

    img_t = read_nifti_mrs(tmp_path / 'xb10_rf_grads_ovs_off.nii.gz')
    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 4096, 16, 4)
    assert np.iscomplexobj(img_t.dataobj)
    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0


def test_XB10_31p_fid(tmp_path):

    # Test 31P FID data (xb10_31p_fid_path)
    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 'xb10_31p_fid',
                           '-o', tmp_path,
                           '-j', str(xb10_31p_fid_path)])

    img_t = read_nifti_mrs(tmp_path / 'xb10_31p_fid.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 2048, 256)
    assert np.iscomplexobj(img_t.dataobj)
    assert hdr_ext['dim_5'] == 'DIM_DYN' # Separate transients.


def test_os_remove(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 've',
                           '-o', tmp_path,
                           '-j', str(ve_path),
                           '--remove_os'])

    img_t = read_nifti_mrs(tmp_path / 've.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 528, 32, 16)
    assert np.iscomplexobj(img_t.dataobj)

    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 4 * img_t.header['pixdim'][4]


def test_VE_fid(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 've_fid',
                           '-o', tmp_path,
                           '-j', str(ve_fid)])

    img_t = read_nifti_mrs(tmp_path / 've_fid.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 4096, 4, 10)
    assert np.iscomplexobj(img_t.dataobj)

    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0


def test_VE_HERCULES(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 'hercules_ve',
                           '-o', tmp_path,
                           '-j', str(hercules_ve)])

    img_t = read_nifti_mrs(tmp_path / 'hercules_ve.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 2080, 32, 4, 56)
    assert np.iscomplexobj(img_t.dataobj)

    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_EDIT'
    assert hdr_ext['dim_7'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0


def test_XA_HERCULES(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 'hercules_xa',
                           '-o', tmp_path,
                           '-j', str(hercules_xa30)])

    img_t = read_nifti_mrs(tmp_path / 'hercules_xa.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 2080, 32, 4, 56)
    assert np.iscomplexobj(img_t.dataobj)

    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_EDIT'
    assert hdr_ext['dim_7'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0


def test_XA_HERMES(tmp_path):

    subprocess.check_call(['spec2nii', 'twix',
                           '-e', 'image',
                           '-f', 'hermes_xa',
                           '-o', tmp_path,
                           '-j', str(hermes_xa50)])

    img_t = read_nifti_mrs(tmp_path / 'hermes_xa.nii.gz')

    hdr_ext_codes = img_t.header.extensions.get_codes()
    hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())

    assert img_t.shape == (1, 1, 1, 4096, 42, 4, 80)
    assert np.iscomplexobj(img_t.dataobj)

    assert hdr_ext['dim_5'] == 'DIM_COIL'
    assert hdr_ext['dim_6'] == 'DIM_EDIT'
    assert hdr_ext['dim_7'] == 'DIM_DYN'

    assert 'AcquisitionStartTime' in hdr_ext.keys()
    assert hdr_ext['AcquisitionStartTime'] == 0.0


def test_hyper_isthmus_special_case(tmp_path):
    subprocess.run([
        'spec2nii', 'twix',
        '-e', 'image',
        '-f', 'isthmus',
        '-o', tmp_path,
        isthmus_update
    ])
    for split in ['ref_short_te', 'ref_edited', 'short_te', 'edited']:
        split_file = (tmp_path / ('isthmus_' + split)).with_suffix('.nii.gz')
        assert split_file.exists()

        curr_img = read_nifti_mrs(split_file)
        hdr_ext_codes = curr_img.header.extensions.get_codes()
        hdr_ext = json.loads(curr_img.header.extensions[hdr_ext_codes.index(44)].get_content())

        if split == 'ref_short_te':
            assert hdr_ext['dim_5'] == 'DIM_COIL'
            assert hdr_ext['dim_6'] == 'DIM_DYN'
        elif split == 'ref_edited':
            assert hdr_ext['dim_5'] == 'DIM_COIL'
            assert hdr_ext['dim_6'] == 'DIM_DYN'
        elif split == 'short_te':
            assert hdr_ext['dim_5'] == 'DIM_COIL'
            assert hdr_ext['dim_6'] == 'DIM_DYN'
        elif split == 'edited':
            assert hdr_ext['dim_5'] == 'DIM_COIL'
            assert hdr_ext['dim_6'] == 'DIM_EDIT'
            assert hdr_ext['dim_7'] == 'DIM_DYN'

        assert 'AcquisitionStartTime' in hdr_ext.keys()
        assert hdr_ext['AcquisitionStartTime'] == 0.0


def test_hyper_isthmus_special_case_phase_correction(tmp_path):
    from mapvbvd import mapVBVD
    # Read raw twix file.
    twixObj = mapVBVD(isthmus_update, quiet=False)[1]
    dataKey = 'image'
    twixObj[dataKey].flagRemoveOS = False
    twixObj[dataKey].squeeze = True
    raw_fid = twixObj[dataKey]['']

    # Apply phase correction
    update_rcv_list  = [0, 0, 0, 0, 180, 180, 180, 180, 0, 0, 0, 0, 180, 180, 180, 180,
                            180, 180, 180, 180, 0, 0, 0, 0, 180, 180, 180, 180, 0, 0, 0, 0]
    update_rcv_array = np.tile(update_rcv_list, 224 // len(update_rcv_list)).astype(float)
    update_rcv_array *= (np.pi / 180)
    hercules_idx = np.arange(34, 264)
    hercules_idx = hercules_idx[hercules_idx % 33 != 0]
    updated_fid = raw_fid.copy()
    updated_fid[:, :, hercules_idx] *= np.exp(-1j * update_rcv_array)[None, None, :]

    # find the angular difference in degrees
    phase_diff = np.degrees(np.angle(updated_fid[0]) - (np.angle(raw_fid[0])))
    # round the degrees and map -180 to +180 degrees
    phase_diff = np.round(phase_diff).astype(int)
    phase_diff = 180 - ((180 - phase_diff) % 360)

    nominal_phase_diff = np.zeros(phase_diff.shape[1], dtype=int)
    nominal_phase_diff[hercules_idx] = np.tile(update_rcv_list, 224 // len(update_rcv_list))
    for coil in range(phase_diff.shape[0]):
        assert np.allclose(nominal_phase_diff, phase_diff[coil])


def test_twix_mrsi_orientation(tmp_path):
    '''Test that the (empty) mrsi has information matching the twix equivalent.'''

    def run_comparison(file_twix, file_dcm, points_before_echo=0):
        subprocess.run(
            ['spec2nii', 'dicom',
             '-o', tmp_path,
             '-f', 'dicom',
             file_dcm])

        subprocess.run(
            ['spec2nii', 'twix',
             '-e', 'image',
             '-o', tmp_path,
             '-f', 'twix',
             file_twix])

        img_d = read_nifti_mrs(tmp_path / 'dicom.nii.gz')
        img_t = read_nifti_mrs(tmp_path / 'twix_empty.nii.gz')
        hdr_ext_codes = img_t.header.extensions.get_codes()
        hdr_ext = json.loads(img_t.header.extensions[hdr_ext_codes.index(44)].get_content())
        assert 'AcquisitionStartTime' in hdr_ext.keys()
        assert hdr_ext['AcquisitionStartTime'] == points_before_echo * img_t.header['pixdim'][4]

        assert np.allclose(img_t.affine, img_d.affine, atol=1E-3)
        assert img_t.shape == img_d.shape

    vb_pairs = [
        ['meas_MID145_csi_se_Tra_sat_FID108735.dat', 'csi_se_Tra_sat_9_1'],
        ['meas_MID143_csi_se_3D_C_S23_5_T20_3_10_FID108733.dat', 'csi_se_3D_C>S23.5>T20.3_10_8_1'],
        ['meas_MID141_csi_se_3D_S_T23_5_C20_3_10_FID108731.dat', 'csi_se_3D_S>T23.5>C20.3_10_7_1'],
        ['meas_MID139_csi_se_3D_T_C23_5_S20_3_10_FID108729.dat', 'csi_se_3D_T>C23.5>S20.3_10_6_1'],
        ['meas_MID137_csi_se_C_S23_5_T20_3_10_FID108727.dat', 'csi_se_C>S23.5>T20.3_10_5_1'],
        ['meas_MID135_csi_se_S_T23_5_C20_3_10_FID108725.dat', 'csi_se_S>T23.5>C20.3_10_4_1'],
        ['meas_MID133_csi_se_T_C23_5_S20_3_10_FID108723.dat', 'csi_se_T>C23.5>S20.3_10_3_1']]

    for pair in vb_pairs:
        twix = siemens_path / 'VBData' / 'Twix' / pair[0]
        dcm = siemens_path / 'VBData' / 'DICOM' / pair[1]
        run_comparison(twix, dcm, points_before_echo=4)

    ve_pairs = [
        ['meas_MID00223_FID62728_csi_se_t_c23_5_s20_3_R10.dat', 'csi_se_t>c23.5>s20.3_R10_4_1'],
        ['meas_MID00225_FID62730_csi_se_s_t23_5_c20_3_R10.dat', 'csi_se_s>t23.5>c20.3_R10_5_1'],
        ['meas_MID00227_FID62732_csi_se_c_s23_5_t20_3_R10.dat', 'csi_se_c>s23.5>t20.3_R10_6_1'],
        ['meas_MID00229_FID62734_csi_se_3D_t_c23_5_s20_3_R10.dat', 'csi_se_3D_t>c23.5>s20.3_R10_7_1'],
        ['meas_MID00231_FID62736_csi_se_3D_s_t23_5_c20_3_R10.dat', 'csi_se_3D_s>t23.5>c20.3_R10_8_1'],
        ['meas_MID00233_FID62738_csi_se_3D_c_s23_5_t20_3_R10.dat', 'csi_se_3D_c>s23.5>t20.3_R10_9_1'],
        ['meas_MID00244_FID62749_csi_se_iso_tra_sat.dat', 'csi_se_iso_tra_sat_14_1']]

    for pair in ve_pairs:
        twix = siemens_path / 'VEData' / 'Twix' / pair[0]
        dcm = siemens_path / 'VEData' / 'DICOM' / pair[1]
        run_comparison(twix, dcm)


def test_XB20_requires_experimental_opt_in():
    hdr = _twix_header_with_version(xb10_eja, 'syngo MR XB20')

    with pytest.raises(ExperimentalConversionError, match='XB20'):
        check_twix_version(hdr)


def test_XB20_experimental_opt_in():
    hdr = _twix_header_with_version(xb10_eja, 'syngo MR XB20')

    with pytest.warns(UserWarning, match='XB20'):
        check_twix_version(hdr, allow_experimental=True)


def test_XA70_requires_experimental_opt_in():
    hdr = _twix_header_with_version(xa30_path, 'syngo MR XA70')

    with pytest.raises(ExperimentalConversionError, match='XA70'):
        check_twix_version(hdr)


def test_XA70_experimental_opt_in():
    hdr = _twix_header_with_version(xa30_path, 'syngo MR XA70')

    with pytest.warns(UserWarning, match='XA70'):
        check_twix_version(hdr, allow_experimental=True)
