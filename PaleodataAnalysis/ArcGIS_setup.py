# Code for ArcGIS Calculate Field setup of Diff_Rot and Diff_Loc

#Diff Rot
# Rename YHS class ***
#Expression
calc_diff(!Processed_Paleo_Rotations.cat!, !Processed_Paleo_Rotations.rot_angle!, !OC_NA_Pole_Wells_Simpson_2001_w_vClass.Rot_Angle!)

#Code Block
def calc_diff(cat, rot1, rot2):
    if cat != 'SRC' and rot1 is not None and rot2 is not None:
        return abs(rot1 - rot2)
    return None



#Diff Loc
# Rename YHS class ***
#Expression

haversine(
!Processed_Paleo_Rotations.cat!,
!Processed_Paleo_Rotations.lat!,
!Processed_Paleo_Rotations.long!,
!OC_NA_Pole_Wells_Simpson_2001_w_vClass.lat!,
!OC_NA_Pole_Wells_Simpson_2001_w_vClass.long!)

#Code Block
import math

def haversine(cat, lat1, lon1, lat2, lon2):	
    # Handle null values safely
    if cat != 'CRB' and None not in (lat1, lon1, lat2, lon2):          
      R = 6371.0  # Earth's radius in kilometers
      
      phi1, phi2 = math.radians(lat1), math.radians(lat2)
      dphi = math.radians(lat2 - lat1)
      dlambda = math.radians(lon2 - lon1)
      
      a = math.sin(dphi / 2.0)**2 + math.cos(phi1) *   math.cos(phi2) * math.sin(dlambda / 2.0)**2
      c = 2 * math.atan2(math.sqrt(a), math.sqrt(1 - a))
      
      return R * c
    return None
