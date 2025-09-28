# -*- coding: utf-8 -*-
"""GBM Clinical Analysis"""
# This Code Performs Survival Analysis of Glioblastoma Patient Cohorts from the GBM Clinical Database

import pandas as pd


data_path = "E:/OneDrive - Washington University in St. Louis/Research/GBM Database/Datasets/GBM Clinical Database.xlsx"
GBM_data = pd.read_excel(data_path, dtype = str)

GBM_data.columns = GBM_data.columns.str.replace(' ', '_')
GBM_data.columns = GBM_data.columns.str.replace('/', '_')





