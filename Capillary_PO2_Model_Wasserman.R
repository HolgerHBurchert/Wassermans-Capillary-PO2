# ==============================================================================
# Wasserman's capillary PO2 as function of fractional capillary distance
# ==============================================================================
# Author: Dr. Holger H. Burchert (holger.burchert@unibas.ch)
# Affiliation: Department of Sport, Exercise and Health - University of Basel, Switzerland

# Main idea:
# 1. Start with arterial PO2
# 2. Convert PO2 to saturation using Severinghaus
# 3. Convert saturation to O2 content
# 4. Let O2 content fall linearly along the capillary
# 5. Adjust the O2 dissociation curve for the local plasma pH (Bohr effect)
# 6. Convert local saturation back to PO2 using the adjusted Severinghaus curve
# 7. Plot PO2 vs fractional capillary distance 
# 8. Calculate inflection points using numerical derivatives

# Simplifications:
# - Illustrative Bohr effect modeled by a linear plasma pH decrease along the capillary
# - Temperature, base excess, and 2,3-DPG remain constant along the capillary
# - No critical PO2 cutoff 
# - Dissolved O2 is neglected

# References:
# Wasserman K. Coupling of external to cellular respiration during exercise: 
# the wisdom of the body revisited. Am J Physiol-Endocrinol Metab 266: E519–E539, 
# 1994. doi: 10.1152/ajpendo.1994.266.4.E519.

# Severinghaus JW. Simple, accurate equations for human blood O2 dissociation 
# computations. J Appl Physiol 46: 599–602, 1979. doi: 10.1152/jappl.1979.46.3.599.

# Ellis RK. Determination of PO2 from saturation. J Appl Physiol 67: 902–902, 1989. 
# doi: 10.1152/jappl.1989.67.2.902.

# Mairbäurl, H., Weber, R.E., 2012. Oxygen transport by hemoglobin. 
# Compr. Physiol. 2, 1463–1489. https://doi.org/10.1002/cphy.c080113

# Okada, Y., Tyuma, I., Sugimoto, T., 1977. Evaluation of Severinghaus’ Equation 
# and Its Modification for 2, 3-Dpg. Jpn. J. Physiol. 27, 135–144. 
# https://doi.org/10.2170/jjphysiol.27.135

# REQUIRED LIBRARIES
# ------------------------------------------------------------------------------
library(pracma)
library(ggplot2)                             

# SEVERINGHAUS'S / ELLIS's EQUATIONS 
# ------------------------------------------------------------------------------
# Convert PO2 to hemoglobin saturation (Severinghaus 1979)
Severinghaus_S <- function(PO2) {
  (((PO2^3 + 150 * PO2)^-1 * 23400) + 1)^-1
}

# Convert hemoglobin saturation to PO2 (Ellis RK 1989)
Severinghaus_PO2 <- function(S) {
  A <- 11700 * (S^-1 - 1)^-1
  B <- (50^3 + A^2)^0.5
  PO2 <- (B + A)^(1/3) - (B - A)^(1/3)
  return(PO2)
}

# Calculate the adjusted P50 (mmHg) from plasma pH = pHpl, temperature = Temp, 
# base excess = BE, and 2,3-diphosphoglycerate = DPG, using the Mairbäurl and 
# Weber (2012) implementation of Severinghaus's model including Okada's equation.
Severinghaus_P50 <- function(pHpl, Temp, BE, DPG) {
  P50    <- 26.86
  logP50 <- log10(P50)  + 
    0.48   * (7.4-pHpl) + 
    0.024  * (Temp-37)  + 
    0.0013 * BE         + 
    (0.135 * DPG)       - # Equation for 2,3-DPG adjustment (Okada 1977)
    0.116
  P50obs <- 10^logP50
  return(P50obs)
}

# Calculate fractional O2 saturation at a given PO2 under adjusted physiological
# conditions by applying the Mairbäurl/Okada P50 correction to the Severinghaus curve.
Severinghaus_Sact <- function(PO2, pHpl, Temp, BE, DPG) {
  P50obs <- Severinghaus_P50(pHpl, Temp, BE, DPG)
  Sact   <- Severinghaus_S(PO2 * 26.86 / P50obs)
  return(Sact)
}


# MODEL ASSUMPTIONS 
# ------------------------------------------------------------------------------
# Hemoglobin concentration, arterial PO2, and the muscle blood flow-to-O2
# consumption ratios used to reproduce Wasserman's capillary PO2 curves.
# The capillary is divided into 300 equally spaced points from artery (0)
# to vein (1).
Hb                 <- 15              # Hemoglobin concentration (g/dL)
PaO2               <- 90              # Arterial PO2 (mmHg)
Qm_VO2m_ratio      <- c(9, 7, 6, 5)   # Muscle blood flow / O2 consumption
capillary_distance <- seq(0, 1, length.out = 300)

# Physiological parameters for adjusting hemoglobin O2 affinity using the
# Mairbäurl/Okada P50 equation. Initially set to standard conditions.
pHpl <- 7.40   # Plasma pH
Temp <- 37.0   # Temperature (degrees Celsius) 
BE   <- 0      # Base excess (mmol/L)
DPG  <- 0.86   # Molar ratio of 2,3-DPG to hemoglobin

# Calculate arterial hemoglobin O2 saturation using the adjusted Severinghaus
# equation, then arterial O2 content from saturation and Hb concentration.
# Dissolved O2 is neglected.
SaO2 <- Severinghaus_Sact(PaO2, pHpl, Temp, BE, DPG)
CaO2 <- 1.34 * Hb * SaO2

# Illustrative Bohr effect: plasma pH decreases linearly during capillary transit, 
# with the same pH profile assumed for all Qm by VO2m ratios.
pHpl_venous <- 7.37   # Assumed venous plasma pH

# COLLECT DATA INTO DATA FRAMES 
# ------------------------------------------------------------------------------
curve_data  <- data.frame()
curve_data_standard <- data.frame()

inflections <- data.frame(
  Qm_VO2m_ratio = numeric(),
  capillary_distance_inflection = numeric(),
  PO2_inflection = numeric()
)

inflections_standard <- data.frame(
  Qm_VO2m_ratio = numeric(),
  capillary_distance_inflection = numeric(),
  PO2_inflection = numeric()
)
# CALCULATE AND COLLECT EACH CURVE 
# ------------------------------------------------------------------------------
for (ratio in Qm_VO2m_ratio) {
  
  # Define the blood-flow-to-O2-consumption ratio:
  #   Qm_VO2m_ratio = Qm / VO2m
  
  # From Fick:
  #   VO2m = Qm * (CaO2 - CvO2)
  
  # Therefore:
  #   CaO2 - CvO2 = VO2m / Qm
  #               = 1 / (Qm / VO2m)
  #               = 1 / Qm_VO2m_ratio
  
  # This gives L O2 / L blood.
  # Convert to mL O2 / dL blood:
  #   1 L O2 / L blood = 100 mL O2 / dL blood
  
  # Therefore:
  #   CaO2 - CvO2 = 100 / Qm_VO2m_ratio
  
  extraction <- 100 / ratio
  O2_content <- CaO2 - extraction * capillary_distance
  S          <- O2_content / (1.34 * Hb)
  
  # Exclude saturation values outside the physiological range (0–100%)
  S[S <= 0 | S >= 1] <- NA
  
  # Assume a linear decrease in plasma pH from the arterial to the venous end
  # of the capillary to illustrate the position-dependent Bohr effect.
  pHpl_local <- pHpl + (pHpl_venous - pHpl) * capillary_distance
  
  # Calculate capillary PO2 with the local pH-dependent Bohr adjustment
  PO2st  <- Severinghaus_PO2(S)
  P50obs <- Severinghaus_P50(pHpl_local, Temp, BE, DPG)
  PO2    <- PO2st * P50obs / 26.86
  
  # Reference curve: maintain arterial pH throughout the capillary
  P50standard <- Severinghaus_P50(pHpl, Temp, BE, DPG)
  PO2standard <- PO2st * P50standard / 26.86
  
  # Store reference curve separately
  curve_data_standard <- rbind(
    curve_data_standard,
    data.frame(
      capillary_distance = capillary_distance,
      PO2 = PO2standard,
      Qm_VO2m_ratio = factor(ratio)
    )
  )
  
  curve_data <- rbind(
    curve_data, 
    data.frame(
      capillary_distance = capillary_distance,
      PO2 = PO2,
      Qm_VO2m_ratio = factor(ratio)
    )
  )
  
  # Calculate first and second derivatives, excluding missing PO2 values
  valid <- !is.na(PO2)
  x     <- capillary_distance[valid]
  y     <- PO2[valid]
  
  dPO2        <- gradient(y, x)
  d2PO2       <- gradient(dPO2, x)
  sign_change <- which(diff(sign(d2PO2)) != 0)
  
  if (length(sign_change) > 0) {
    i <- sign_change[1]
    
    inflections <- rbind(
      inflections,
      data.frame(
        Qm_VO2m_ratio = ratio,
        capillary_distance_inflection = x[i],
        PO2_inflection = y[i]
      )
    )
  }
  
  # Calculate inflection points of the standard curves (constant pH 7.40)
  valid_standard <- !is.na(PO2standard)
  x_standard     <- capillary_distance[valid_standard]
  y_standard     <- PO2standard[valid_standard]
  
  dPO2standard  <- gradient(y_standard, x_standard)
  d2PO2standard <- gradient(dPO2standard, x_standard)
  
  sign_change_standard <- which(diff(sign(d2PO2standard)) != 0)
  
  if (length(sign_change_standard) > 0) {
    i <- sign_change_standard[1]
    
    inflections_standard <- rbind(
      inflections_standard,
      data.frame(
        Qm_VO2m_ratio = ratio,
        capillary_distance_inflection = x_standard[i],
        PO2_inflection = y_standard[i]
      )
    )
  }
  
}

# BUILD PLOT
# ------------------------------------------------------------------------------
p <- ggplot(
  curve_data,
  aes(x = capillary_distance, y = PO2, group = Qm_VO2m_ratio)
) +
  
  # Reference curves: constant pH 7.40
  geom_line(
    data = curve_data_standard,
    colour = "grey80",
    linewidth = 0.8
  ) +
  
  # Bohr-adjusted curves: pH 7.40 to 7.37
  geom_line(
    colour = "black",
    linewidth = 0.8
  )+
  
  # Inflection points of Bohr-adjusted curves
  # Inflection points of standard curves (constant pH 7.40)
  geom_point(
    data = inflections_standard,
    aes(
      x = capillary_distance_inflection,
      y = PO2_inflection
    ),
    inherit.aes = FALSE,
    colour = "grey55",
    size = 2
  ) +
  
  # Inflection points of Bohr-adjusted curves
  geom_point(
    data = inflections,
    aes(
      x = capillary_distance_inflection,
      y = PO2_inflection
    ),
    inherit.aes = FALSE,
    colour = "black",
    size = 2
  ) +
  
  # Reference ODC inflection
  geom_hline(
    yintercept = 21.5,
    linetype = "dashed"
  ) +
  
  annotate(
    "text",
    size = 2.8,
    x = 0.35,
    y = 15,
    label = "'PO'[2]~'at standard HbO'[2]~'inflection'",
    parse = TRUE,
    vjust = -0.4
  ) +
  
  # Ratio 5 label (curve ends before x = 1)
  annotate(
    "text",
    x = 0.98,
    y = 3,
    label = "5",
    hjust = -0.3
  ) +
  
  # Labels for curves reaching the venous end
  geom_text(
    data = subset(
      curve_data,
      capillary_distance == max(capillary_distance)
    ),
    aes(
      label = as.character(Qm_VO2m_ratio)
    ),
    hjust = -0.3,
    show.legend = FALSE
  ) +
  
  scale_x_continuous(
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0.02, 0.12))
  ) +
  
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 20),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  labs(
    x = "Fractional capillary distance",
    y = expression("Capillary " * PO[2] * " (mmHg)")
  ) +
  
  theme_classic()

print(p)

ggsave("Figure_2B.pdf", p, width = 90, height = 100, units = "mm")

# ggsave(
#   filename    = "capillary_PO2.tiff",
#   plot        = p,
#   device      = "tiff",
#   width       = 90,
#   height      = 100,
#   units       = "mm",
#   dpi         = 600,
#   compression = "lzw"
# )

# Compare inflection points with and without the capillary pH change
print(inflections)
print(inflections_standard)


# Session information for reproducibility
session_info <- c(capture.output(sessionInfo()),"", capture.output(rstudioapi::versionInfo()))
writeLines(session_info, "session_info.txt") 
