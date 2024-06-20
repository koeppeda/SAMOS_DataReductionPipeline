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
from astropy.coordinates import SkyCoord
import glob
import pandas as pd
import numpy as np
import ccdproc
from ccdproc import CCDData, ImageFileCollection
from abc import ABC


class DataOrganize(ABC):

    def __init__(self, datadir, workdir):
        """
        Assuming the data directory looks like the following:
            YYYYMMDD
                |
                |--- Masks (contains texts files of DMD patterns, filename should contain unit)
                |
                |--- ImagerData (contains raw data from SAMOS imager)
                |
                |--- SpecData (contains raw data from SAMOS spectroscopic camera)

        Input:
            datadir - path to raw data directory.  Raw data dir should be named for the date of observation YYYYMMDD
            workdir - path to working directory for processed data
        
        """
        self.work_dir = workdir
        self.raw_data_dir = datadir
    
        self.obsid = os.path.split(datadir)[1] 


        self.bias_filelist = None
        self.flat_filelist = None
        self.comp_filelist = None
        self.science_filelist = None
        self.field_filelist = None
        
        self.groups = None
        self.header_keys = ['naxis','date','slit','date-obs','obstype','object',
                    'exptime','obsra','obsdec','grating','cam_targ','grt_targ',
                    'filter','filter2','gain','rdnoise','roi','wavmode']
        
        # list of hduls at the current processing state.
        self.current_proc_hduls = None 
        self.current_proc_state = None  # b : bias/dark corrected 
                                        # m : stray mirror light subtracted (ALLIM where mirrors all go to imager)
                                        # t : trimmed
                                        # s : stitched
                                        # f : flat corrected 
                                        # x : 1D spectrum extracted
                                        # l : wavelength solution

        
    def open_hdul(self, filename):
        fpath = Path(f"{self.raw_data_dir}/{filename}")

        return fits.open(fpath, unit='adu')