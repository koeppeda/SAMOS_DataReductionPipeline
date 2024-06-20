import sys

import os
from pathlib import Path

SAMOS_ROOT = os.getenv("SAMOS_ROOT")
sys.path.insert(0, SAMOS_ROOT)
raw_image_path = Path(SAMOS_ROOT, 'SAMOS_Data/')
print(raw_image_path)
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


from ImageOrganize import ImageOrganize
from SpecOrganize import SpecOrganize 

