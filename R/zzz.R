.onAttach <- function(libname, pkgname) {
    packageStartupMessage(
        # "piCurve 0.2.4 loaded:: Windows parallel bug in Fit_piModel() fixed."
        # "piCurve 0.2.5 loaded:: DataType_piCurve handles imbalanced more delicately now using both adjR2 & AIC"
        # "piCurve 0.2.6 loaded:: DataType_piCurve updated, handling imbalanced photoinhibition data more delicately with detection limit of 5% drop in PR"
        # "piCurve 0.2.7 loaded:: DataType_piCurve debugged, handling imbalanced data more delicately."
        # "piCurve 0.2.8 loaded:: bugs fixed; default parallel computing choice is set on 1 for Windows users."
        # "piCurve 0.2.9 loaded:: Improved data classification: added R2 threshold (0.5) for high-variance cases."
        # "piCurve 0.3.0 loaded:: DarkReactionRate_R option is added to the optimizer; see ?Fit_piModel."
        # "piCurve 0.3.1 loaded::  Plot_piCurve debugged."
        # "piCurve 0.3.2 loaded::  Fit_piModel debugged."
        # "piCurve 0.3.3 loaded::  New feature added, see ?absCoef."
        # "piCurve 0.3.4 loaded:: solar declination angle can now be computed, see ?solar_declination_piCurve"
        # "piCurve 0.3.5 loaded:: solar zenith angle can now be computed, see ?solar_zenith_angle_piCurve"
        # "piCurve 0.3.6 loaded:: new feature added, see ?atmospheric_mass_piCurve"
        # "piCurve 0.3.7 loaded:: new feature added, see ?ozone_depth_piCurve"
        # "piCurve 0.3.8 loaded:: new feature added, see ?sea_surface_irradiance_piCurve"
        # "piCurve 0.3.9 loaded:: feature update using embedded database, see ?sea_surface_irradiance_piCurve"
        # "piCurve 0.4.0 loaded:: new feature added, see ?PAR_sea_surface_piCurve()"
        # "piCurve 0.4.1 loaded:: bugs fixed, see ?PAR_sea_surface_piCurve()"
        # "piCurve 0.4.2 loaded:: new feature upgraded, see ?PAR_sea_surface_piCurve()"
        # "piCurve 0.4.3 loaded:: feature updated, see ?solar_zenith_angle_piCurve()"
        # "piCurve 0.4.4 loaded:: new feature added, see ?day_length_piCurve()"
        # "piCurve 0.4.5 loaded:: extraterrestrial_irradiance_corrected debugged."
        # "piCurve 0.4.6 loaded:: Module II: Clear-Sky Surface Irradiance is debugged."
        "piCurve 0.4.7 loaded:: documentations of module II are updatd."
    )
}

