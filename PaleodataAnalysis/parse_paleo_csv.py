import os
import pandas as pd
import pmagpy.pmag as pmag
import arcpy
import csv
from pathlib import Path
from arcgis.features import GeoAccessor

# Python.exe needs to be in ArcGIS:  C:\Program Files\ArcGIS\Pro\bin\Python\envs\arcgispro-py3\python.exe

def process(file_path, sites_preprocessed):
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

    # Handle polarity reversals (flip negative inclinations and their declinations by 180°)
    def normalize_polarity(row):
        dec = row['norm_dec']
        inc = row['norm_inc']
        if inc < 0:
            return (dec + 180) % 360, -inc
        return dec, inc

    # Raw site data files which need some aggregation to arrive at D estimates
    if not sites_preprocessed:

        df[['norm_dec', 'norm_inc']] = df.apply(
            lambda row: pd.Series(normalize_polarity(row)), axis=1
        )
        
        site_results = []
        for location, group in df.groupby('location'):

            dir_list = group[['norm_dec', 'norm_inc']].values.tolist()

            # Calculate Fisher mean using PmagPy
            fisher_mean = pmag.fisher_mean(dir_list)
            if 'alpha95' not in fisher_mean:
                print(f"Can't get Fisher mean stats in {file_path}")
                
            mean_dec = fisher_mean['dec']
            mean_inc = fisher_mean['inc']
            alpha95 = fisher_mean['alpha95']
            n_samples = len(dir_list)

            av_age = group['Ma'].mean()
            lat_n = group['lat'].mean()
            long_e = group['long'].mean()
            # Calculate net tectonic rotation relative to stable North America (ref_dec = 0.0)
            rotation_angle = (mean_dec - 0.0 + 180) % 360 - 180
            rotation_rate = rotation_angle / av_age

            site_entry = {
                'file_name': Path(file_path).name,
                'location': location,
                'N': n_samples,
                'lat': round(lat_n, 3),
                'long': round(long_e, 3),
                'D': round(mean_dec, 3),
                'I': round(mean_inc, 3),
                'ma_av': round(av_age, 3),
                'alpha_95': round(alpha95, 3),
                'rot_Angle': round(rotation_angle, 3),
                'rot_Rate': round(rotation_rate, 3)
            }
            site_results.append(site_entry)
        return site_results
    else: # Preprocessed files - Declination is rotation
        site_results = []
        for index, row in df.iterrows():
            # Calculate net tectonic rotation relative to stable North America (ref_dec = 0.0)
            rotation_angle = (row['norm_dec'] - 0.0 + 180) % 360 - 180
            rotation_rate = rotation_angle / row['Ma']
            site_entry = {
                'file_name': Path(file_path).name,
                'location': row['location'],
                'N': row['N'],
                'lat': round(row['lat'], 3),
                'long': round(row['long'], 3),
                'D': round(row['norm_dec'], 3),
                'I': round(row['norm_inc'], 3),
                'ma_av': round(row['Ma'], 3),
                'alpha_95': 0,
                'rot_Angle': round(rotation_angle, 3),
                'rot_Rate': round(rotation_rate, 3)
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
        results = process(file_path, row['site_preprocessed'] == 'True')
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

