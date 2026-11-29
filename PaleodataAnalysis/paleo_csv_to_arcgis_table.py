import os
import pandas as pd
import pmagpy.pmag as pmag
import arcpy
import csv
import numpy as np
from pathlib import Path
from arcgis.features import GeoAccessor

# Python.exe needs to be in ArcGIS:  C:\Program Files\ArcGIS\Pro\bin\Python\envs\arcgispro-py3\python.exe

# Converts the following column names from processed csv data into ArcGIS paleo data tables
# In -> Out
# {filename} -> Filename
# location -> location
# cat -> cat {CR - coast range basalt, CRB - Columbia River basalt, SR - Snake River calderas}
# N -> N
# lat -> lat
# long -> long
# norm_dec -> D
# norm_inc -> I
# ma_av -> Ma
# alpha_95 -> alpha_95
# {norm_dec} -> rot_angle
# {norm_dec, ma_av} -> rot_rate

def process(file_path):
    df = pd.read_csv(file_path)
    print (f"\n{df}")

    # Clean numerical fields
    df['lat'] = pd.to_numeric(df['lat'], errors='coerce')
    df['long'] = pd.to_numeric(df['long'], errors='coerce')
    df['Ma'] = pd.to_numeric(df['Ma'], errors='coerce')
    df['norm_dec'] = pd.to_numeric(df['norm_dec'], errors='coerce')
    df['norm_inc'] = pd.to_numeric(df['norm_inc'], errors='coerce')
    df['N'] = pd.to_numeric(df['N'], errors='coerce')

    # Drop any rows with dir_dec or dir_inc not set
    df = df.dropna(subset=['norm_dec', 'norm_inc'])
    # Track only post-accection volcanics
    df = df[df['Ma'] <= 50.0]

    # Convert MagIC 0-360 longitude to standard -180 to 180 for ArcGIS
    df['long'] = df['long'].apply(lambda lon: lon - 360 if lon > 180 else lon)

    site_results = []
    for index, row in df.iterrows():
        # Calculate net tectonic rotation relative to stable North America (ref_dec = 0.0)
        site_entry = {
            'file_name': Path(file_path).name,
            'location': row['location'],
            'cat': row['cat'],
            'N': row['N'],
            'lat': round(row['lat'], 3),
            'long': round(row['long'], 3),
            'D': round(row['norm_dec'], 3),
            'I': round(row['norm_inc'], 3),
            'ma_av': round(row['Ma'], 3),
            'alpha_95': 0,
            'rot_Angle': round(row['Rot'], 3),
            'rot_Rate': round(row['Rot'] / row['Ma'], 3),
            'delta_rot': np.nan,
            'delta_loc': np.nan
        }
        site_results.append(site_entry)
    return site_results

# Main program
file_csv = "PaleoDataFileList.csv"
df_summary = pd.DataFrame()
with open(file_csv, mode='r', encoding='utf-8', newline='') as file:
    reader = csv.DictReader(file)
    for row in reader:
        paleoFilesPath = "PaleomagDataSources/"
        file_path = paleoFilesPath + row['file_name']
        results = process(file_path)
        csv_frame = pd.DataFrame(results)
        df_summary = pd.concat([df_summary, csv_frame], ignore_index=True)


script_dir = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else os.getcwd()
gdb_name = "PaleomagData.gdb"
gdb_path = os.path.join(script_dir, gdb_name)

# Create the file geodatabase if it doesn't already exist
if not arcpy.Exists(gdb_path):
    arcpy.management.CreateFileGDB(script_dir, gdb_name)
    print(f"Created new file geodatabase at: {gdb_path}")

output_feature_class = os.path.join(gdb_path, "Processed_Paleo_Rotations")

# Convert DataFrame into a Spatially Enabled DataFrame (SEDF)
sedf = GeoAccessor.from_xy(
    df_summary, 
    x_column="long",  
    y_column="lat",  
    sr=4326 # WGS 1984
)

# Export directly to a File Geodatabase Feature Class
sedf.spatial.to_featureclass(location=output_feature_class)

# Code for use inside ArcGIS Calculate Field tool 
import math
def haversine(lat1, lon1, lat2, lon2):
    if None in (lat1, lon1, lat2, lon2):
        return None
    R = 6371.0
    dlat = math.radians(lat2 - lat1)
    dlon = math.radians(lon2 - lon1)
    a = math.sin(dlat / 2) ** 2 + math.cos(math.radians(lat1)) * math.cos(math.radians(lat2)) * math.sin(dlon / 2) ** 2
    c = 2 * math.atan2(math.sqrt(a), math.sqrt(1 - a))
    return R * c

