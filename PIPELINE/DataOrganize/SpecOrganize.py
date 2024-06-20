from __future__ import print_function
import sys
import os
from pathlib import Path

SAMOS_ROOT = os.getenv("SAMOS_ROOT")
sys.path.insert(0, SAMOS_ROOT)
raw_image_path = Path(SAMOS_ROOT, 'SAMOS_Data/')
import json
#print('Main working directory is: %s'%(sys.path[0]))
from PIPELINE.SAMOSHelpers import check_header_notes
from astropy.io import fits
from astropy.nddata import CCDData
from astropy.coordinates import SkyCoord
import glob
import pandas as pd
import numpy as np
import ccdproc as ccdp

from abc import ABC
from scipy import ndimage


from PIPELINE.DataOrganize.DataOrganize import DataOrganize

from copy import deepcopy

import logging
log = logging.getLogger(__name__)

class SpecOrganize(DataOrganize):

    def __init__(self, datadir, workdir=os.getcwd()):
        super().__init__(datadir, workdir)
        self.work_dir = workdir
        self.raw_data_dir = datadir

        self.proc_dir = os.path.join(workdir, 'SpecProc')

        if not os.path.exists(self.proc_dir):
            os.mkdir(self.proc_dir)
            


        self.obsid = os.path.split(datadir)[1] 

        self.raw_ifc = ccdp.ImageFileCollection(Path(datadir))

        self.bias_filelist = None
        self.flat_filelist = None
        self.comp_filelist = None
        self.science_filelist = None
        self.field_filelist = None
        
        # group files based on name of object to separate science and calibration exposures 
        self.groups = [self.raw_ifc.files_filtered(object=group) for group in list(set(self.raw_ifc.values(keyword='object')))]
        
        
        self.header_keys = ['naxis','date','slit','date-obs','obstype','object',
                    'exptime','obsra','obsdec','grating','cam_targ','grt_targ',
                    'filter','filter2','gain','rdnoise','roi','wavmode']
        
        
    
    def subtract_overscan(self, hdul, trim=True, median=True):
        """
        Subtract overscan.

        Input:
            hdul : astropy.io.fits.HDUList

        Output:
            out_hdul : astropy.io.fits.HDUList
                - list of overscan subtracted image HDUs.
        """
        

       # ccd1, ccd2, ccd3, ccd4 =  [CCDData.read(fpath, hdu=i, unit='adu') for i in range(1,5)]
        phdu, ccd1, ccd2, ccd3, ccd4 = hdul

        ccd1_os = ccdp.subtract_overscan(CCDData(ccd1.data, unit='adu'), fits_section=ccd1.header['BIASSEC'], median=median)
        ccd2_os = ccdp.subtract_overscan(CCDData(ccd2.data, unit='adu'), fits_section=ccd2.header['BIASSEC'], median=median)
        ccd3_os = ccdp.subtract_overscan(CCDData(ccd3.data, unit='adu'), fits_section=ccd3.header['BIASSEC'], median=median)
        ccd4_os = ccdp.subtract_overscan(CCDData(ccd4.data, unit='adu'), fits_section=ccd4.header['BIASSEC'], median=median)


        hdu1 = fits.ImageHDU(data=ccd1_os.data, header=deepcopy(ccd1.header))
        hdu2 = fits.ImageHDU(data=ccd2_os.data, header=deepcopy(ccd2.header))
        hdu3 = fits.ImageHDU(data=ccd3_os.data, header=deepcopy(ccd3.header))
        hdu4 = fits.ImageHDU(data=ccd4_os.data, header=deepcopy(ccd4.header))

        try:
            procstep = 'b'+phdu.header['PROCSTEP']
        except KeyError:
            procstep = 'b'
        
        phdu.header['PROCSTEP'] = procstep
        hdu1.header['PROCSTEP'] = procstep
        hdu2.header['PROCSTEP'] = procstep
        hdu3.header['PROCSTEP'] = procstep
        hdu4.header['PROCSTEP'] = procstep

        

        out_hdul = fits.HDUList([phdu, hdu1, hdu2, hdu3, hdu4])
        if trim:
            t_out_hdul = self.trim_ccd(out_hdul)
            return t_out_hdul
        else:
            return out_hdul

    def trim_ccd(self, hdul):
        """
        Trim off edges/overscan region.

        Input:
            hdul : astropy.io.fits.HDUList

        Output:
            out_hdul : astropy.io.fits.HDUList
                - list of trimmed image HDUs.
        """        

        phdu, ccd1, ccd2, ccd3, ccd4 = hdul

        ccd1_trim = ccdp.trim_image(CCDData(ccd1.data, unit='adu'), fits_section=ccd1.header['TRIMSEC'], add_keyword={'TRIMMED' : 'T'})
        ccd2_trim = ccdp.trim_image(CCDData(ccd2.data, unit='adu'), fits_section=ccd2.header['TRIMSEC'], add_keyword={'TRIMMED' : 'T'})
        ccd3_trim = ccdp.trim_image(CCDData(ccd3.data, unit='adu'), fits_section=ccd3.header['TRIMSEC'], add_keyword={'TRIMMED' : 'T'})
        ccd4_trim = ccdp.trim_image(CCDData(ccd4.data, unit='adu'), fits_section=ccd4.header['TRIMSEC'], add_keyword={'TRIMMED' : 'T'})

        header1 = deepcopy(ccd1.header)

        header2 = deepcopy(ccd2.header)

        header3 = deepcopy(ccd3.header)

        header4 = deepcopy(ccd4.header)

        hdu1 = fits.ImageHDU(data=ccd1_trim.data, header=header1)
        hdu2 = fits.ImageHDU(data=ccd2_trim.data, header=header2)
        hdu3 = fits.ImageHDU(data=ccd3_trim.data, header=header3)
        hdu4 = fits.ImageHDU(data=ccd4_trim.data, header=header4)

        try:
            procstep = 't'+phdu.header['PROCSTEP']
        except KeyError:
            procstep = 't'
        
        phdu.header['PROCSTEP'] = procstep
        hdu1.header['PROCSTEP'] = procstep
        hdu2.header['PROCSTEP'] = procstep
        hdu3.header['PROCSTEP'] = procstep
        hdu4.header['PROCSTEP'] = procstep


        out_hdul = fits.HDUList([phdu, hdu1, hdu2, hdu3, hdu4])
        return out_hdul
    

    def stitch_sami_frames(self, hdul, rotate=False):
        """
        Stitch the SAMI extension frames together using header information

        Input:
            hdul : astropy.io.fits.HDUList
            
            rotate : bool 
                - whether correct image rotation from misaligned SAMI dewar

        Output:
            ccd : CCDData 
                -copy of original fits with stitched data array as primary extension
        """
        
        in_phdu, hdu1, hdu2, hdu3, hdu4 = hdul

        det_colspan, det_rowspan = hdu1.header['DETSIZE'].replace("[", "").replace("]", "").split(",")

        det_ncols = int(det_colspan.split(":")[1])
        det_nrows = int(det_rowspan.split(":")[1])

        print("rows: {}, cols: {}".format(det_nrows, det_ncols))
        ccd = np.zeros((det_nrows,det_ncols))
        print("ccd shape: {}".format(ccd.shape))


        ext1_colspan, ext1_rowspan = hdu1.header['DETSEC'].replace("[", "").replace("]", "").split(",")
        ext1_col_first, ext1_col_last = int(ext1_colspan.split(":")[0])-1, int(ext1_colspan.split(":")[1])
        ext1_row_first, ext1_row_last = int(ext1_rowspan.split(":")[0])-1, int(ext1_rowspan.split(":")[1])
    
        ext2_colspan, ext2_rowspan = hdu2.header['DETSEC'].replace("[", "").replace("]", "").split(",")
        ext2_col_first, ext2_col_last = int(ext2_colspan.split(":")[0])-1, int(ext2_colspan.split(":")[1])
        ext2_row_first, ext2_row_last = int(ext2_rowspan.split(":")[0])-1, int(ext2_rowspan.split(":")[1])

        ext3_colspan, ext3_rowspan = hdu3.header['DETSEC'].replace("[", "").replace("]", "").split(",")
        ext3_col_first, ext3_col_last = int(ext3_colspan.split(":")[0])-1, int(ext3_colspan.split(":")[1])
        ext3_row_first, ext3_row_last = int(ext3_rowspan.split(":")[0])-1, int(ext3_rowspan.split(":")[1])

        ext4_colspan, ext4_rowspan = hdu4.header['DETSEC'].replace("[", "").replace("]", "").split(",")
        ext4_col_first, ext4_col_last = int(ext4_colspan.split(":")[0])-1, int(ext4_colspan.split(":")[1])
        ext4_row_first, ext4_row_last = int(ext4_rowspan.split(":")[0])-1, int(ext4_rowspan.split(":")[1])



        ccd[ext1_row_first:ext1_row_last, ext1_col_first:ext1_col_last] = hdu1.data
        ccd[ext2_row_first:ext2_row_last, ext2_col_first:ext2_col_last] = hdu2.data
        ccd[ext3_row_first:ext3_row_last, ext3_col_first:ext3_col_last] = hdu3.data
        ccd[ext4_row_first:ext4_row_last, ext4_col_first:ext4_col_last] = hdu4.data

        if rotate:
            ccd = ndimage.rotate(ccd, 22.45)
            ccd = ccd[2140:3330, 730:4675] # this just trims off the upper and lower pixels
        
        phdu_header = deepcopy(in_phdu.header)
        # phdu_header['NAXIS'] = (2, 'number of data axes ')
        # phdu_header['NAXIS1'] = (ccd.shape[1], 'length of data axis 1')
        # phdu_header['NAXIS2'] = (ccd.shape[0], 'length of data axis 2')
        phdu_header['STITCHED'] = ('T', 'Data from extensions combined ')
        phdu_header['GAIN'] = (hdu1.header['GAIN'], 'gain expected for amp 111 (e-/ADU)')
        phdu_header['RDNOISE'] = (hdu1.header['RDNOISE'], 'read noise expected for amp 111 (e-)')

        try:
            procstep = 's'+phdu_header['PROCSTEP']
        except KeyError:
            procstep = 's'
        
        phdu_header['PROCSTEP'] = procstep

        phdu = fits.PrimaryHDU(data = ccd, header=phdu_header)
        
        out_hdul = fits.HDUList([phdu, hdu1, hdu2, hdu3, hdu4])

        return out_hdul
        