# Makes tests/data/madison_pond.csv, the pond of the regression tests: a run of aquaclim
# (~/Documents/GitHub/aquaclim, or the folder in AQUACLIM_DIR) on the weather of the tests'
# microclimate (tests/data/madison_microclimate.rds, the open side), a pond 1 m deep at
# the rim and 100 m2 in area, with the rain of Madison spread evenly over the hours
# (0.1 mm/h, about 880 mm a year): its depth, ice and water temperatures. Only needed again if the tests should have another pond:
#   Rscript tests/make_pond.R
script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
test_dir <- normalizePath(dirname(sub("^--file=", "", script)))
aquaclim_dir <- Sys.getenv("AQUACLIM_DIR", path.expand("~/Documents/GitHub/aquaclim"))
source(file.path(aquaclim_dir, "R", "aquaclim.R"))
climate <- readRDS(file.path(test_dir, "data", "madison_microclimate.rds"))
hours <- length(climate$solar_global_W_m2)
sigma <- 5.670374419e-8
weather <- aqua_weather(data.frame(
  time_s = (seq_len(hours) - 1) * 3600, temperature_air_C = climate$open_temperature_air_C,
  humidity_air_percent = climate$open_humidity_air_percent, wind_speed_m_s = climate$open_wind_speed_m_s,
  solar_W_m2 = climate$solar_global_W_m2, zenith_deg = climate$zenith_deg,
  diffuse_fraction = climate$diffuse_fraction,
  longwave_sky_W_m2 = sigma * (climate$open_temperature_sky_C + 273.15)^4,
  rainfall_mm = 0.1, snow_depth_m = 0, snow_density_kg_m3 = 300))
run <- run_aqua(weather, aqua_parameters(depth_max_m = 1, area_m2 = 100, latitude_deg = 43.07,
                                         light_attenuation_per_m = 3), aqua_settings())
pond <- run[c("depth_m", "ice_m", grep("^temperature_[0-9]+_C$", names(run), value = TRUE))]
utils::write.csv(signif(pond, 10), file.path(test_dir, "data", "madison_pond.csv"), row.names = FALSE)
cat("depth", range(pond$depth_m), "m; water", range(as.matrix(pond[-1])), "C\n")
