from __future__ import print_function
import sys
sys.path.insert(0,"/Users/danakoeppe/allSAMOS/SAMOS_DRP/SAMOS_Draft/SAMOS_DataReductionPipeline/")

import os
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

from pathlib import Path

class DataOrganize(ABC):

    def __init__(self, datadir, workdir):
        """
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
