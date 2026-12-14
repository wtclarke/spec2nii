This document contains the Spec2nii release history in reverse chronological order.

0.8.19 (Tuesday 15th December 2026)
-----------------------------------
- Added CI tests for Windows.
- Added experimental support for Siemens DICOM and TWIX with `--allow_experimental` flag.


0.8.18 (Tuesday 8th December 2026)
----------------------------------
- Added safeguards on optional Philips DICOM and UIH DICOM metadata fields.
- Added `AcquisitionStartTime` field in Siemens TWIX and Bruker metadata.

0.8.17 (Monday 16th November 2026)
----------------------------------
- Added special case handling of VOI position for Siemens DICOM VE12 SVS data.
- Added Python 3.15 support
- Dropped Python 3.10 support

0.8.16 (Wednesday 11th November 2026)
-------------------------------------
- Added TWIX conversion of Siemens XB data.

0.8.15 (Wednesday 29th July 2026)
---------------------------------
- Added receiver phase correction for ISTHMUS XA50/60 data.

0.8.14 (Monday 6th July 2026)
-----------------------------
- Expanded dependency to textual version 8.

0.8.13 (Thursday 25th June 2026)
--------------------------------
- Added ability to 'inspect' Bruker data folders, printing some useful information about available data formats.
- Added support on Bruker fid_proc.64 files.
- Added support on Bruker rawdata files.
- Apply ppm offset correction on FID and rawdata.
- Added zero padding option for FID and rawdata.
- Bug fix on MRSI 2dseq being in frequency domain.
- Bumped dependency to Brukerapi 0.2.5.

0.8.12 (Wednesday 20th May 2026)
--------------------------------
- Handle DICOMs missing series and instance numbers (generated through Siemens retrorecon).
- Special case handling of ViennaCrt sequence for VE DICOM.
- Bumped dependency to nifti-mrs 1.4.1

0.8.11 (Monday 20th April 2026)
-------------------------------
- Fix issues arising in coil names and 31P Siemens CSI with missing DICOM VOI fields.

0.8.10 (Monday 20th April 2026)
-------------------------------
- Backend only: moved from `versioneer` to `setuptools_scm`

0.8.9 (Monday 20th April 2026)
------------------------------
- Automatically remove zero-valued elements from the 5th and higher dimensions when those indices are entirely empty across the spectral and remaining higher dimensions.
- Added a hidden `--keep_zero_valued` option to preserve zero-valued higher-dimension elements when needed.
- Added handling for GE `PROBE-sL` sequence. This sequence and the prior `slaser` WIP will generate separated (ecc vs quantification) water references.
- GE p-file pipeline now handles MR31 data.
- Local build now available using [pixi](https://pixi.prefix.dev/latest/installation/)
- Added creation of OFF/ON file from UIH `svs_mega` sequence
- UIH svs with wref in DICOM tag `'0065', 'ff07'` will generate a water reference.

0.8.8 (Tuesday 14th April 2026)
-------------------------------
- Added 'clean' subcommand for updating invalid header extensions 
- Special case handling of DICOM files for dkd_svs_slaser_moconav - awaiting test data.
- Remove Python 3.9 (eol) from supported versions, add 3.14.
- Automatic encoding detection for SPAR and rda files (by chardet)

0.8.7 (Wednesday 8th October 2025)
----------------------------------
- Fixed issue with anonymised spar data

0.8.6 (Thursday 27th March 2025)
--------------------------------
- Added Isthmus sequence handling for siemens twix format (including tests)

0.8.5 (Thursday 31st October 2024)
----------------------------------
- Add special case handling for DICOM dkd_svs_mslaser_msspnav sequence
- More GE HBCD sequence adjustments.
- Python 3.13 compatibility and testing, scipy dependency now >=1.13

0.8.4 (Monday 23rd September 2024)
----------------------------------
- GE HBCD sequence adjustments.

0.8.3 (Tuesday 9th August 2024)
-------------------------------
- Fix for multiple GE HBCD sequence names (again).

0.8.2 (Tuesday 9th July 2024)
-----------------------------
- Fix for multiple GE HBCD sequence names.

0.8.1 (Wednesday 3rd July 2024)
-------------------------------
- Bug fix for GE HBCD sequence.

0.8.0 (Wednesday 3rd July 2024)
-------------------------------
- Dropped support for Python 3.8 (EOL imminent), added support and testing for 3.12.
- Compatibility with Numpy 2.0

0.7.4 (Thursday 18th April 2024)
--------------------------------
- Refinements and improvements to the GE SVS pipeline from Mark Mikkelsen.
- Add support for older jMRUI text formats which have a slightly different syntax. With thanks to Donnie Cameron.
- Handle odd case of XA like .twix headers in a VX baseline scan
- Improved (and validated) handling of Dinesh Deelchand's slaser sequences with integrated references (`svs_slaser(voi)_dkd(2)`)

0.7.3 (Tuesday 12th March 2024)
-------------------------------
- Siemens .rda format now had corrected and validated orientations (tested on VE11 baseline).
- Siemens .rda format now handles MRSI/CSI data and matches DICOM output. Validated on VE11 baseline data.
- Fixes in Siemens Twix special case for universal editing sequence (HERMES conditions).
- Added handling of custom Bruker sequences `mt_sLASER`, `mt_MEGA_sLASER_V35` and `cl_STELASER_PA360_b`.
- Philips vendor MEGA-PRESS handled through DICOM pathway. Thanks to Sandeep Ganji and Yansong Zhao for their help.

0.7.2 (Thursday 7th December 2023)
----------------------------------
- SpectralWidth now added to header extension automatically to match bids specification.
- NIfTI-MRS V0.8 now generated.
- Better handling of philips spar/sdat tags and singleton dimensions.
- Fixed bug where no name was set when a mixed folder of imaging and spectroscopy dicom was provided.

0.7.1 (Tuesday 7th November 2023)
---------------------------------
- The --anon flag can be passed with any call to anonymise after writing files.
- The Siemens enhanced dicom filetype pathway now handles CSI data.
- Fixed issue with RDA files having latin1 encoding. Thanks to gaunab on github. Fixes Issue #96.
- Now support GE p-files up to version 30.0.

0.7.0 (Saturday 5th August 2023)
--------------------------------
- Fixed a bug in Philips Classic DICOM orientations (supplementing the fixes to Enhanced DICOM in `0.6.11`)
- Updated Hyper sequence special case for Siemens twix and GE.

0.6.11 (Friday 28th July 2023)
------------------------------
- Fixed a bug in Philips spar/sdat orientations - this will affect voxels with rotations in more than one axes.
- Fixed a bug in Philips DICOM orientations - this will affect voxels with rotations in more than one axes.
- Python 3.7 now in [end of life](https://devguide.python.org/versions/) status and is no longer supported.
- `spec2nii dump/extract/insert` can now be used to inspect and fix non-compliant NIfTI-MRS files.

0.6.10 (Monday 10th July 2023)
------------------------------
- Stop tests being vendored as a top-level package. Bug introduced in `0.6.9`.

0.6.9 (Friday 7th July 2023)
----------------------------
- Add handling for the `fidall` sequence in GE.
- Add handling for the `slaser` sequence in GE.
- Update to nifti-mrs-tools 1.0.0 API.
- Minor code fixes contributed by the community.

0.6.8 (Wednesday 22nd March 2023)
---------------------------------
- Added handling for the GE jpress sequence (for JH HURCULES sequence)
- Added twix handling of the HYPER (smm_svs_herc_hyper) sequence (added by Aaron Gudmundson)
- Better handling of partial acquisitions of Siemens and Philips HYPER sequence.

0.6.7 (Wednesday 15th March 2023)
---------------------------------
- `spec2nii insert` can now insert a compliant header object into a non-compliant NIfTI file to generate a new NIfTI-MRS file.
- `spec2nii insert` can now update dwelltime using the optional `--dwelltime` argument.

0.6.6 (Thursday 9th March 2023)
-------------------------------
- Added in ability to generate empty NIfTI-MRS for twix-pathway MRSI scans.

0.6.5 (Wednesday 8th February 2023)
-----------------------------------
- Fixed bug in philips and rda metadata translation functions.

0.6.4 (Tuesday 7th February 2023)
---------------------------------
- Added first pass at new `spec2nii auto` feature with automatic conversion for some formats.

0.6.3 (Monday 6th February 2023)
--------------------------------
- Added handling for GE presscsi and probe-s sequences.

0.6.2 (Sunday 5th February 2023)
--------------------------------
- Handle HYPER references in SPAR/SDAT pipeline
- Handle HURCULES/HERMES (smm_svs_herc) sequence in XA twix format.
- Changed behaviour of Siemens DICOM `spec2nii dicom` to recursively glob directory argument.
- Better error output when encountering MR Image SOPClassUID.

0.6.1 (Wednesday 18th January 2023)
-----------------------------------
- Fixed conjugation issue introduced by new nifti-mrs package dependency
- SPAR/SDAT pipeline now handles HYPER special case.
- Data/list pipeline now handles HYPER special case.
- Fixed issue with XA Twix PatientSex and TxOffset attributes.
- Re-enable Bruker conversion.

0.6.0 (Wednesday 11th January 2023)
-----------------------------------
- NIfTI-MRS creation/handling/verification now performed by nifti-mrs package.

0.5.0 (Friday 2nd December 2022)
--------------------------------
- NIfTI-MRS version 0.6
- Handle locale specific decimal separators in rda format.
- Added special-case handling of the mgs_svs_ed(_universal) for twix data inputs.
- Modified repository structure. Siemens and Philips files now have dedicated directories.
- Support Python 3.11
- Enable automatic Pypi upload and move to pyproject.toml file build.
- Bruker conversion currently limited to numpy installations <1.20.0. Awaiting brukerapi package update.

0.4.9 (Friday 4th November 2022)
--------------------------------
- Handle FID sequence in twix converter.
- Code lint updates
- Updated versioneer.

0.4.8 (Sunday 2nd October 2022)
-------------------------------
- Updated citation information with publication of NIfTI-MRS paper.
- Updated README information.
- Added check that file had been written successfully.
- Minor under the hood changes

0.4.7 (Sunday 11th September 2022)
----------------------------------
- Add tests for previous Siemens SOP UID DICOM types from VB line scanners.
- Fixed bug in Siemens RDA header read. Still no orientation tests for RDA format.
- Siemens VX line dicom files will now sum arrays of TE values.
- Added better ID of the Siemens implementation of the standardised SLASER sequence (as DICOM).
- Added provisional support for the GE slaser_cni sequence.
- Added handling of LCModel RAW files lacking header information.
- Included code and spelling fixes kindly contributed by Dimitri Papadopoulos

0.4.6 (Friday 8th July 2022)
----------------------------
- Fix GE p file incorrect TR and TE. Were expressed in microseconds.

0.4.5 (Friday 8th July 2022)
----------------------------
- Improved handling of Siemens DICOM files. Now explicitly handle Siemens Syngo Non Image Storage or MRSpectroscopyStorage DICOM types, regardless of scanner baseline.

0.4.4 (Thursday 28th April 2022)
--------------------------------
- Improved handling of Philips enhanced DICOM
- WIP handling of Philips classic DICOM, more test data required.
- SPAR/SDAT Philips data can now be reshaped ont eh command line using the -s and -t commands.
- Corrected phase convention for Siemens NumarisX (XA) line DICOM data. This was reversed (conjugated) compared to VX line.
