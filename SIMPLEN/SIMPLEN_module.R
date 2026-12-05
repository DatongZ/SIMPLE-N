# ##
# This script contains only the newly added N module for public preview. The processes in original SIMPLE are intentionally excluded
# Due to ongoing collaborations and unpublished research, the complete SIMPLE-N model is not yet publicly available
# ##


UpperLimitGrowthLength <- 300
Nstress_after_biomass <- 1000 # kg ha-1

# ==============================================================================
# 1. Date and weather functions
# ==============================================================================


# ==============================================================================
# 2. Water-stress and ARID functions
# ==============================================================================


# ==============================================================================
# 3. SIMPLE crop growth functions
# ==============================================================================


# ==============================================================================
# 4. SIMPLE Main functions
# ==============================================================================

SIMPLE <- function(
    para,
    weather_in,
    Nitrogen_in,
    ARID_in,
    FHarv = UpperLimitGrowthLength
)
  
{
  # --------------------------------------------------------------------------
  # 1. Read species and cultivar parameters
  # --------------------------------------------------------------------------
  
  
  # --------------------------------------------------------------------------
  # 2. Determine simulation length and crop start
  # --------------------------------------------------------------------------
  
  
  # --------------------------------------------------------------------------
  # 3. Initialize daily result table
  # --------------------------------------------------------------------------
  
  
  # --------------------------------------------------------------------------
  # 4. Water stress
  # --------------------------------------------------------------------------
  
  
  # --------------------------------------------------------------------------
  # 5. Thermal time
  # --------------------------------------------------------------------------
  
  
  # --------------------------------------------------------------------------
  # 6. heat stress
  # --------------------------------------------------------------------------
  
  
  # --------------------------------------------------------------------------
  # 7. Temperature and CO2 response
  # --------------------------------------------------------------------------
  
  
  # --------------------------------------------------------------------------
  # 8. I50A and I50B
  # --------------------------------------------------------------------------
  
  
  # --------------------------------------------------------------------------
  # 9. fSolar water effect
  # --------------------------------------------------------------------------
  
  
  # --------------------------------------------------------------------------
  # 10. fSolar development and senescence
  # --------------------------------------------------------------------------
  
  
  # --------------------------------------------------------------------------
  # 11. Determine maturity day
  # --------------------------------------------------------------------------
  
  
  # --------------------------------------------------------------------------
  # 12. Add phenology dates
  # --------------------------------------------------------------------------
  
 
  # --------------------------------------------------------------------------
  # 13. N balance and crop N uptake
  # --------------------------------------------------------------------------
  
  Result$SoilN[1] <- para$Nitrogen_ini
  Result$PlantN[1] <- 0 # seed N is not represented explicitly
  Nitrogen_in$FertDateI <- StrtoDate(Nitrogen_in$FertDate)
  Result$Max_N_uptake_rate <- Result$fSolar * Nuptake_coef
  
  for (ni in 1:nrow(Result)){
    dateni <- Result$DATE[ni]
    
    # Fertilizer can be applied before sowing.
    if (dateni %in% Nitrogen_in$FertDateI) {
      # Sum in case multiple fertilizer records occur on the same date.
      Ninput_ni <- sum(
        Nitrogen_in$Ninput[Nitrogen_in$FertDateI == dateni],
        na.rm = TRUE
      )
    }else{
      Ninput_ni <- 0
    }
    
    if (ni > 1){
      Result$SoilN[ni] <- Result$SoilN[ni-1] + Ninput_ni
      # Carry plant N forward through pre-sowing days and all crop days.
      Result$PlantN[ni] <- Result$PlantN[ni-1]
    }else{
      Result$SoilN[ni] <- Result$SoilN[ni] + Ninput_ni
    }
    
    # ----------------------------------------------------------------------
    # N leaching from the well-mixed root-zone reservoir
    # ----------------------------------------------------------------------
    # The mineral-N pool is assumed to be uniformly mixed in the same
    # root-zone water reservoir used by the water-balance module.
    #
    # WBD = root-zone water storage before drainage (mm)
    # DR  = drainage leaving the root zone (mm)
    #
    # Daily N leaching is proportional to the fraction of root-zone water
    # removed by drainage:
    #   N_leaching = SoilN * DR / WBD
    water_before_drainage <- Result$WBD[ni]
    drainage_ni <- Result$Drainage[ni]

    if (
      is.finite(water_before_drainage) &&
      water_before_drainage > 0 &&
      is.finite(drainage_ni) &&
      drainage_ni > 0
    ) {
      leaching_fraction <- min(
        1,
        max(0, drainage_ni / water_before_drainage)
      )
    } else {
      leaching_fraction <- 0
    }

    Result$N_leaching[ni] <-
      Result$SoilN[ni] * leaching_fraction

    Result$SoilN[ni] <-
      Result$SoilN[ni] - Result$N_leaching[ni]

    if (ni == 1) {
      Result$N_leaching_cum[ni] <- Result$N_leaching[ni]
    } else {
      Result$N_leaching_cum[ni] <-
        Result$N_leaching_cum[ni - 1] +
        Result$N_leaching[ni]
    }

    # Soil mineral-N concentration after drainage.
    # WAT is the remaining root-zone water storage (mm).
    water_Nzone <- Result$WAT[ni]

    if (is.finite(water_Nzone) && water_Nzone > 0) {
      Result$SoilN_conc[ni] <-
        Result$SoilN[ni] / water_Nzone * 100
    } else {
      Result$SoilN_conc[ni] <- 0
    }

    # Crop N uptake
    if (dateni >= sowingDate) {
      fn_Ncon <- Result$SoilN_conc[ni] /
        (K_Nuptake + Result$SoilN_conc[ni])
      
      fn_ARID <- min(
        1,
        1 - (ARID_in$ARID[ni] - Nmobility_thres) /
          (1 - Nmobility_thres)
      )
      fn_ARID <- max(0, fn_ARID)
      
      N_uptake <- Result$Max_N_uptake_rate[ni] * fn_Ncon * fn_ARID
      
      if (Result$SoilN[ni] > N_uptake){
        Result$SoilN[ni] <- Result$SoilN[ni] - N_uptake
        Result$PlantN[ni] <- Result$PlantN[ni] + N_uptake
      }else{
        Result$PlantN[ni] <- Result$PlantN[ni] + Result$SoilN[ni]
        Result$SoilN[ni] <- 0
      }
    }
  }
  
  
  # --------------------------------------------------------------------------
  # 14. Biomass and yield
  # --------------------------------------------------------------------------
  
  # Potential daily biomass increment before N stress.
  dBiomass_potential <- Biomassfunction(
    Result$fSolar[bi],
    Result$Radiation[bi],
    Result$F_CO2[bi],
    Result$F_Temp[bi],
    Result$F_Water[bi],
    Result$F_Heat[bi],
    RUE
  )
  
  Result$Nstress[bi] <- 1
  
  # N stress determined by the critical N dilution curve (CNDC)
  if (biomass_previous > Nstress_after_biomass) {
    Result$CN[bi] <- para$CN_a *
      (biomass_previous / 1000) ** (-para$CN_b)
    
    Result$PlantN_conc[bi] <-
      Result$PlantN[bi] / biomass_previous * 100
    
    Result$Nstress[bi] <- min(
      1,
      Result$PlantN_conc[bi] / Result$CN[bi]
    )
  }
  
  # Apply N stress only to the current day's biomass increment.
  Result$dBiomass[bi] <-
    dBiomass_potential * Result$Nstress[bi]
  
  Result$Biomass[bi] <-
    biomass_previous + Result$dBiomass[bi]

}
