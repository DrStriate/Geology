#Diff Rot
# Rename YHS class ***
#Expression
calc_diff(!Processed_Paleo_Rotations.cat!, !Processed_Paleo_Rotations.rot_angle!, !OC_NA_Pole_Wells_Simpson_2001_w_vClass.Rot_Angle!)

#Code Block
def calc_diff(cat, rot1, rot2):
    if cat != 'SRC' and rot1 is not None and rot2 is not None:
        return abs(rot1 - rot2)
    return None
