import math

def haversine(lat1, lon1, lat2, lon2):
    # Handle null values safely
    if None in (lat1, lon1, lat2, lon2):
        return None
        
    R = 6371.0  # Earth's radius in kilometers (use 3958.8 for miles, 6371000.0 for meters)
    
    phi1, phi2 = math.radians(lat1), math.radians(lat2)
    dphi = math.radians(lat2 - lat1)
    dlambda = math.radians(lon2 - lon1)
    
    a = math.sin(dphi / 2.0)**2 + math.cos(phi1) * math.cos(phi2) * math.sin(dlambda / 2.0)**2
    c = 2 * math.atan2(math.sqrt(a), math.sqrt(1 - a))
    
    return R * c
