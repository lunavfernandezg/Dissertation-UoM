# TERMINAL COMMANDS FOR THIS CODE
# python3 -m venv venv --> Create a virtual environment for poliastro 
# source venv/bin/activate --> Activate virtual environment
# python -m pip install pandas --> Install pandas 
# pip list --> to check that verything has been downloaded

# python3 -m pip install astropy poliastro scipy matplotlib --> Install al poliastro libraries
# command k --> deletes all info from terminal 

# =============================================================================
# IMPORT LIBRARIES  
# =============================================================================
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.time import Time
from poliastro.bodies import Sun, Earth, Mars
from poliastro.iod.vallado import lambert
from poliastro.ephem import Ephem
from poliastro.twobody.orbit import Orbit

# =============================================================================
# USER SETTINGS
# =============================================================================
# Interplanetary Bodies involved
departure_body = Earth
arrival_body = Mars
output_csv = "LambertSolutionsDeltaV.csv" # Name of output file

# =============================================================================
# TRANSFER WINDOWS
# =============================================================================
# Date ranges for departure and arrival --> Barycentric Dynamical Time (TDB) scale
dep_start = Time("2026-01-01", scale="tdb")
dep_end   = Time("2036-12-31", scale="tdb")

arr_start = Time("2026-06-01", scale="tdb")
arr_end   = Time("2037-06-01", scale="tdb")

# Resolution of departure and arrival date grids [days]
step_days = 3

#==============================================================================
# PHYSICAL CONSTANTS
#==============================================================================
dose_rate = 1.84    # [mSv/day] Average GCR dose during solar minimum at 1 AU
AU_km = 149597870.7 # [km] Astronomical Unit

# Earth parameters 
mu_E = 398600.4418  # [km^3/s^2] Gravitational Parameter Earth
R_E  = 6378.1363    # [km] Radius Earth (mean)
h_LEO = 200         # [km] Altitude of Low Earth Orbit
r_LEO = R_E + h_LEO # [km] Radius of Earth-centred orbit

# Mars constants
mu_M = 42828.375214  # [km^3/s^2] Gravitational Parameter Mars
R_M  = 3396.19       # [km] Radius Mars (mean)
h_LMO = 250          # [km] Altitude of Low Mars Orbit
r_LMO = R_M + h_LMO  # [km] Radius of Mars-centred orbit 

# =============================================================================
# CALCULATIONS
# =============================================================================

# Generate equally spaces dates within windows
def get_dates(start, end, step):
    return start + (np.arange(0, (end - start).to_value(u.day), step) * u.day)

# Date arrays
dep_dates = get_dates(dep_start, dep_end, step_days)
arr_dates = get_dates(arr_start, arr_end, step_days)

records = []

# Departure/Arrival Matrix
print(f"Running Lambert sweep: {len(dep_dates)} dep x {len(arr_dates)} arr...") 


for d_date in dep_dates:

    #===============================
    # Find Earth State at departure 
    #===============================
    
    # Earth ephemeris at selected departure date (wrt. Sun)
    E_orbit = Ephem.from_body(Earth, d_date) 
    ss_dep = Orbit.from_ephem(Sun, E_orbit, d_date) # Convert ephemeris into heliocentric orbit
    
    for a_date in arr_dates:

        # Calculate Time of FLight (TOF) of trajectory
        tof = (a_date - d_date).to(u.s)
        tof_days_val = (a_date - d_date).to_value(u.day) # [days]
        if tof.value <= 0: # Eliminate negative or zero TOF values
            continue


        if 120 <= tof_days_val <= 400: # Filter trajectories, exclude extremely long & short 

            #===============================
            # Find Mars State at arrival 
            #===============================

            # Mars ephemeris at selected arrival date (wrt. Sun)
            M_orbit = Ephem.from_body(Mars, a_date)
            ss_arr = Orbit.from_ephem(Sun, M_orbit, a_date) # Sun Synchronous Orbit at arrival

        
            try:

                #===============================
                # Solve Lambert's Problem
                #===============================

                # Find V required to connect Earth's departure position to Mars' arrival position for each TOF
                v_dep, v_arr = lambert(Sun.k, ss_dep.r, ss_arr.r, tof) 

                
                # Calculate v_inf vector with units, convert everything to km/s
                v_dep_kms = v_dep.to(u.km / u.s)        # [km/s] Velocity of Shuttle at departure
                v_arr_kms = v_arr.to(u.km / u.s)        # [km/s] Velocity of Shuttle at arrival
                v_earth_kms = ss_dep.v.to(u.km / u.s)   # [km/s] Velocity of Earth at departure (wrt. Sun)
                v_mars_kms = ss_arr.v.to(u.km / u.s)    # [km/s] Velocity of Mars at departure (wrt. Sun)

                #===============================
                # Hyperbolic excess velocities
                #===============================    

                v_inf_dep_vec = v_dep_kms - v_earth_kms # [km/s] Relative velocity btn spacecraft and Earth (under Earth G influence)
                v_inf_arr_vec = v_mars_kms - v_arr_kms  # [km/s] Relative velocity btn Mars and spacecraft (no Mars G influence)

                # Convert from vectors to scalar magnitudes 
                v_inf_dep_mag = np.linalg.norm(v_inf_dep_vec.value) 
                v_inf_arr_mag = np.linalg.norm(v_inf_arr_vec.value)

                #===============================
                # Characteristic Launch Energy (C3)
                #===============================  

                c3_km2_s2 = v_inf_dep_mag**2 # [km^2/s^2]

                
                #===============================
                # Earth Departure delta V
                #=============================== 
                v_circ_E = np.sqrt(mu_E / r_LEO)                            # [km/s] Velocity of circular orbit around Earth
                v_escape_E = np.sqrt(v_inf_dep_mag**2 + 2 * mu_E / r_LEO)   # [km/s] Escape velocity from Earth orbit (circular to hyperbolic)
                delta_v_escape = v_escape_E - v_circ_E                      # [km/s] Required impulsive escape manoeuvre
                
                # Mars capute delta v
                v_circ_M = np.sqrt(mu_M / r_LMO)                            # [km/s] Velocity of circula orbit around Mars
                v_capture_M = np.sqrt(v_inf_arr_mag**2 + 2 * mu_M / r_LMO)  # [km/s] Capture velocity of Mars orbit (at periapsis)
                delta_v_capture = v_capture_M - v_circ_M                    # [km/s] Required impulsive insertion manoeuvre

                delta_v_total = delta_v_escape + delta_v_capture # [km/s] Total delta V for journey

                # Filter to reject trajectories exceeding limits 
                if c3_km2_s2 > 50 or delta_v_total > 20:
                    continue

                # =============================================================================
                # Radiation model
                # =============================================================================

                # Reconstruct heliocentric transfer orbit using dep. position and dep. V
                ss_trans = Orbit.from_vectors(Sun, ss_dep.r, v_dep, epoch=d_date)

                # Number of samples along transfer
                sample_size = 15 
                sample_times = np.linspace(0, tof_days_val, sample_size)
                flux_sum = 0

                
                for t_step in sample_times:

                    # Find heliocentric distance througout transfer
                    r_vector = ss_trans.propagate(t_step * u.day).r
                    r_mag_km = np.linalg.norm(r_vector.to_value(u.km)) # [km] Magnitude of distance from Sun
                    r_au = r_mag_km / AU_km                            # [AU] Magnitude of distance from Sun

                    # Inverse square law approximation (simplified)
                    instant_dose_rate = dose_rate * (1.0 / (r_au**2))
                    flux_sum += instant_dose_rate
                
                # Cumulative approximated radiation dose
                mission_radiation_vec = (flux_sum / sample_size) * tof_days_val
                mission_radiation_mag = np.linalg.norm(mission_radiation_vec)

                # Filter radiation deadly trajectories
                if mission_radiation_mag > 600:
                    continue

                #=================================
                # Record feasible results in csv.
                #=================================   
        
                records.append({
                    'dep_jd': d_date.jd,
                    'arr_jd': a_date.jd,
                    'tof_days': tof_days_val,
                    'v_inf_dep' : v_inf_dep_mag,
                    'v_inf_arrival': v_inf_arr_mag,
                    'total_deltaV' : delta_v_total,
                    'c3_launch': c3_km2_s2,
                    'total_rad_dose': mission_radiation_mag,
                    'distance_sun' : r_mag_km
                })
                
            except Exception:
                # Skip failed transfers (e.g. 180 degree issues)
                continue

# =============================================================================
# EXPORT RESULTS
# =============================================================================

df = pd.DataFrame(records)
df.to_csv(output_csv, index=False)
print(f"Export complete. Saved {len(df)} rows to {output_csv}")

if not df.empty:
    print(f"Minimum Radiation Dose found: {df['total_rad_dose'].min():.2f} mSv")

# =============================================================================
# PRINT OPTIMUM TRAJECTORIES
# =============================================================================
if not df.empty:
    # FIND OPTIMAL MISSIONS
    min_rad_idx  = df['total_rad_dose'].idxmin()
    min_fuel_idx = df['c3_launch'].idxmin()
    min_deltaV_idx = df['total_deltaV'].idxmin()
    
    # Minimum radiation trajectory
    best_rad_val  = df.loc[min_rad_idx, 'total_rad_dose']
    best_rad_dep  = Time(df.loc[min_rad_idx, 'dep_jd'], format='jd').to_value('iso', subfmt='date')
    best_rad_arr  = Time(df.loc[min_rad_idx, 'arr_jd'], format='jd').to_value('iso', subfmt='date')
    best_rad_c3   = df.loc[min_rad_idx, 'c3_launch'] # The C3 for min rad
    best_rad_dv   = df.loc[min_rad_idx, 'total_deltaV']   # Added Delta V
    best_rad_tof  = df.loc[min_rad_idx, 'tof_days']

    # Minimu fuel trajectory 
    best_fuel_c3  = df.loc[min_fuel_idx, 'c3_launch']
    best_fuel_rad = df.loc[min_fuel_idx, 'total_rad_dose'] # The Rad for min C3
    best_fuel_dep = Time(df.loc[min_fuel_idx, 'dep_jd'], format='jd').to_value('iso', subfmt='date')
    best_fuel_arr = Time(df.loc[min_fuel_idx, 'arr_jd'], format='jd').to_value('iso', subfmt='date')
    best_fuel_dv  = df.loc[min_fuel_idx, 'total_deltaV']   # Added Delta V
    best_fuel_tof = df.loc[min_fuel_idx, 'tof_days']

    # Minimum delta V trajectory
    best_deltav_c3  = df.loc[min_deltaV_idx, 'c3_launch']
    best_deltav_rad = df.loc[min_deltaV_idx, 'total_rad_dose'] # The Rad for min C3
    best_deltav_dep = Time(df.loc[min_deltaV_idx, 'dep_jd'], format='jd').to_value('iso', subfmt='date')
    best_deltav_arr = Time(df.loc[min_deltaV_idx, 'arr_jd'], format='jd').to_value('iso', subfmt='date')
    best_deltav_dv  = df.loc[min_deltaV_idx, 'total_deltaV']   # Added Delta V
    best_deltav_tof = df.loc[min_deltaV_idx, 'tof_days']

    
    #=================================
    # Print summary tables
    #================================= 
    print("\n" + "="*72)
    print("                 TRADE-OFF SUMMARY")
    print("="*72)
    
    print(f"{'PARAMETER':<20} | {'MIN RADIATION':<12} | {'MIN FUEL (C3)':<12} | {'MIN DELTA V':<12} ") 
    print("-" * 72)
    print(f"{'Departure Date':<20} | {best_rad_dep:<12} | {best_fuel_dep:<12} | {best_deltav_dep:<12}") 
    print(f"{'Arrival Date':<20} | {best_rad_arr:<12} | {best_fuel_arr:<12} | {best_deltav_arr:<12}") 
    print(f"{'TOF [Days]':<20} | {best_rad_tof:<12.1f} | {best_fuel_tof:<12.1f} | {best_deltav_tof:<12.1f}")
    print(f"{'Radiation [mSv]':<20} | {best_rad_val:<12.2f} | {best_fuel_rad:<12.2f} | {best_deltav_rad:<12.2f}")
    print(f"{'Launch C3 [km2/s2]':<20} | {best_rad_c3:<12.2f} | {best_fuel_c3:<12.2f} | {best_deltav_c3:<12.2f}")
    print(f"{'Total Delta V [km/s]':<20} | {best_rad_dv:<12.2f} | {best_fuel_dv:<12.2f} | {best_deltav_dv:<12.2f}")
    
    print("="*72)
    
else:
    print("\n[!] No valid trajectories found for the selected constraints.")
