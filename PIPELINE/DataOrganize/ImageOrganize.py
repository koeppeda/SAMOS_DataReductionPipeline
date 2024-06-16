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
from abc import ABC

from pathlib import Path

from PIPELINE.DataOrganize.DataOrganize import DataOrganize

class ImageOrganize(DataOrganize):

    def __init__(self, datadir, workdir=os.getcwd()):
        super().__init__(datadir, workdir)
        self.work_dir = workdir
        self.raw_data_dir = datadir

        self.proc_dir = os.path.join(workdir, 'ImProc')

        if not os.path.exists(self.proc_dir):
            os.mkdir(self.proc_dir)


        self.obsid = os.path.split(datadir)[1] 

        self.raw_ifc = ccdproc.ImageFileCollection(Path(datadir))

        self.bias_filelist = None
        self.flat_filelist = None
        self.comp_filelist = None
        self.science_filelist = None
        self.field_filelist = None
        
        self.groups = None
        self.header_keys = ['naxis','date','slit','date-obs','obstype','object',
                    'exptime','obsra','obsdec','grating','cam_targ','grt_targ',
                    'filter','filter2','gain','rdnoise','roi','wavmode']