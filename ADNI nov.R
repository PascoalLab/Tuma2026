#Libraries 
{
  library(tidyverse)
  library(survival)
  library("survminer")
  library(dataneuroDatabases)
  library("devtools")
  library(dataneuroDatabases)
}

### ----- ADNI ----

##LOAD ADNI
{ADNIptau <- read.csv("C:/Users/tumarl/OneDrive - UPMC/Documents/ADNI/ptau/UPENN_PLASMA_FUJIREBIO_QUANTERIX.csv")
ADNICDR <- read.csv("C:/Users/tumarl/OneDrive - UPMC/Documents/ADNI/CDR.csv")
ADNIAB <- read.csv("C:/Users/tumarl/OneDrive - UPMC/Documents/ADNI/ADSP_PHC_PET_Amyloid_Simple_28Aug2025.csv")
ADNIDEM <- read.csv("C:/Users/tumarl/OneDrive - UPMC/Documents/ADNI/PTDEMOG_08Sep2025.csv")
ADNIpettau <- read.csv("C:/Users/tumarl/OneDrive - UPMC/Documents/ADNI/ADNI ADSP_PHC_PET_Tau_Detailed_21Aug2025.csv")
ADNIAPOE <- read.csv("C:/Users/tumarl/OneDrive - UPMC/Documents/ADNI/APOERES_20Oct2025.csv") 
ADNIMMSE <- read.csv("C:/Users/tumarl/OneDrive - UPMC/Documents/ADNI/MMSE_06Oct2025.csv") %>%
  filter(MMSCORE != -1)

ADNICDR <- ADNICDR %>% filter(!is.na(CDRSB))

ADNIAB <- ADNIAB %>%
  mutate(PHC_SCANDATE = as.Date(PHC_SCANDATE, format = "%m/%d/%Y"))

ADNICDR <- ADNICDR %>% mutate(VISDATE = as.Date(VISDATE))
ADNIptau <- ADNIptau %>% mutate(EXAMDATE = as.Date(EXAMDATE, format = "%m/%d/%Y"))

ADNIptau2 <- read.csv("C:/Users/tumarl/OneDrive - UPMC/Documents/ADNI/FNIHBC_BLOOD_BIOMARKER_TRAJECTORIES_26Jun2024 2.csv")
}

##pTau`s using only UPENN + FUJIBIO (n=239 not in UPENN, loses only 8)
{
ADNIptau2 = ADNIptau2 %>% 
  filter(TESTNAME == "pTau217" & PLASMA_BIOMARKER == "Fuji_plasma_ptau217")

ADNIptau2 <- ADNIptau2 %>% 
  rename(pT217_F = TESTVALUE)

ADNIptau$EXAMDATE <- as.Date(ADNIptau$EXAMDATE)
ADNIptau2$EXAMDATE <- as.Date(ADNIptau2$EXAMDATE)

ADNIptau$pT217_F <- as.numeric(ADNIptau$pT217_F)
ADNIptau2$pT217_F <- as.numeric(ADNIptau2$pT217_F)

ADNIptau <- bind_rows(ADNIptau, ADNIptau2)
}

## Earliest pTAU within 2y of AB, or cloestes if >2y, or earliest if no AB# Create all combinations of EXAMDATE and PHC_SCANDATE per RID
# Function to select the best EXAMDATE for a given RID
select_best_examdate <- function(rid_data, ab_data) {
  rid <- unique(rid_data$RID)
  ab_dates <- ab_data %>% filter(RID == rid) %>% pull(PHC_SCANDATE)
  
  if (length(ab_dates) == 0) {
    # RID not in ADNIAB: return earliest EXAMDATE
    return(rid_data %>% slice_min(EXAMDATE, n = 1))
  }
  
  # Compute date differences
  rid_data <- rid_data %>%
    mutate(
      closest_diff = map_dbl(EXAMDATE, function(exam_date) {
        min(abs(difftime(exam_date, ab_dates, units = "days")))
      }),
      within_2yrs = map_lgl(EXAMDATE, function(exam_date) {
        any(abs(difftime(exam_date, ab_dates, units = "days")) <= 365*2)
      })
    )
  
  # Prefer earliest EXAMDATE within 2 years
  within_window <- rid_data %>% filter(within_2yrs)
  if (nrow(within_window) > 0) {
    return(within_window %>% slice_min(EXAMDATE, n = 1))
  }
  
  # Otherwise, return EXAMDATE closest to any PHC_SCANDATE
  return(rid_data %>% slice_min(closest_diff, n = 1))
}

# Apply the function to each RID
ADNIptau_filtered <- ADNIptau %>%
  group_by(RID) %>%
  group_split() %>%
  map_df(~ select_best_examdate(.x, ADNIAB))

## Create the MasterADNI data frame
MasterADNI <- data.frame(
  Source = rep("ADNI", nrow(ADNIptau_filtered)),
  RID = ADNIptau_filtered$RID,
  EXAMDATE = ADNIptau_filtered$EXAMDATE,
  ptau217 = ADNIptau_filtered$pT217_F
  )

## AB date and Cents 
{# Ensure dates are in Date format
MasterADNI <- MasterADNI %>%
  mutate(EXAMDATE = as.Date(EXAMDATE))

ADNIAB <- ADNIAB %>%
  mutate(PHC_SCANDATE = as.Date(PHC_SCANDATE))

# Function to find closest scan date and centiloid value
find_closest_ab <- function(rid, exam_date) {
  ab_subset <- ADNIAB %>% filter(RID == rid)
  
  if (nrow(ab_subset) == 0) {
    return(tibble(ABdate = NA, Cents = NA))
  }
  
  ab_subset <- ab_subset %>%
    mutate(diff = abs(as.numeric(PHC_SCANDATE - exam_date))) %>%
    slice_min(order_by = diff, n = 1)
  
  return(tibble(ABdate = ab_subset$PHC_SCANDATE, Cents = ab_subset$PHC_CENTILOIDS))
}

# Apply function to each row of MasterADNI
MasterADNI <- MasterADNI %>%
  rowwise() %>%
  mutate(tmp = list(find_closest_ab(RID, EXAMDATE))) %>%
  unnest(cols = c(tmp)) %>%
  ungroup()
}
## AB after ptau time (2 years too much)
MasterADNI <- MasterADNI %>%
  mutate(
    AB_after_ptau = as.numeric(ABdate - EXAMDATE),
    AB_too_late = case_when(
      is.na(AB_after_ptau) ~ NA_real_,
      abs(AB_after_ptau) > (365 * 2) ~ 1,
      TRUE ~ 0
    )
  )

### ------- CDR ----------

##Closest CDR
{# Ensure dates are in Date format
MasterADNI <- MasterADNI %>%
  mutate(EXAMDATE = as.Date(EXAMDATE))

ADNICDR <- ADNICDR %>%
  mutate(VISDATE = as.Date(VISDATE))

# Function to find closest VISDATE and corresponding CDGLOBAL and CDRSB
find_closest_cdr <- function(rid, exam_date) {
  cdr_subset <- ADNICDR %>% filter(RID == rid)
  
  if (nrow(cdr_subset) == 0) {
    return(tibble(CDRdate = NA, CDGLOBAL = NA, CDRSB = NA))
  }
  
  cdr_subset <- cdr_subset %>%
    mutate(diff = abs(as.numeric(VISDATE - exam_date))) %>%
    slice_min(order_by = diff, n = 1)
  
  return(tibble(CDRdate = cdr_subset$VISDATE,
                CDGLOBAL = cdr_subset$CDGLOBAL,
                CDRSB = cdr_subset$CDRSB))
}

# Apply the function to each row in MasterADNI
MasterADNI <- MasterADNI %>%
  rowwise() %>%
  mutate(tmp = list(find_closest_cdr(RID, EXAMDATE))) %>%
  unnest(cols = c(tmp))
  }

## Difference time pTau to CDR, too far if greater than (+ or -) 2y
# Create a column with the difference in days between CDRdate and EXAMDATE
MasterADNI <- MasterADNI %>%
  mutate(CDR_after_ptau = as.numeric(CDRdate - EXAMDATE),
         CDR_too_far = ifelse(CDR_after_ptau > 365 * 2 | CDR_after_ptau < -365 * 2, 1, 0))

## ---- Change ---- 

##ADNICDR Follow up
{# Step 1: Filter ADNICDR to keep only RIDs present in MasterADNI
ADNICDRFU <- ADNICDR %>%
  filter(RID %in% MasterADNI$RID)

# Step 2: Create lookup vectors for EXAMDATE and CDRdate
exam_lookup <- setNames(MasterADNI$EXAMDATE, MasterADNI$RID)
cdr_lookup <- setNames(MasterADNI$CDRdate, MasterADNI$RID)

# Step 3: Filter rows where VISDATE is more than 90 days after both EXAMDATE and CDRdate
ADNICDRFU <- ADNICDRFU %>%
  filter(
    VISDATE > exam_lookup[as.character(RID)] + 90,
    VISDATE > cdr_lookup[as.character(RID)] + 90
  )
  }


# Change and Change date 
{compute_change <- function(rid, cdsob_value) {
  subset_cdr <- ADNICDRFU %>% filter(RID == rid)
  
  if (nrow(subset_cdr) == 0) {
    return(data.frame(Change = 9, `Change_date` = NA))
  }
  
  if (cdsob_value >= max(subset_cdr$CDRSB, na.rm = TRUE)) {
    change <- 0
    change_date <- max(subset_cdr$VISDATE, na.rm = TRUE)
  } else {
    change <- 1
    filtered <- subset_cdr %>%
      filter(CDRSB > cdsob_value) %>%
      arrange(VISDATE)  # Sort by VISDATE instead of CDRSB
    change_date <- filtered$VISDATE[1]
  }
  
  return(data.frame(Change = change, `Change_date` = change_date))
}

# Apply the function row-wise
MasterADNI <- MasterADNI %>%
  rowwise() %>%
  mutate(temp = list(compute_change(RID, CDRSB))) %>%
  unnest(cols = c(temp)) %>%
  ungroup()

#ChangeInterval
MasterADNI$ChangeInterval <- as.numeric(MasterADNI$Change_date - MasterADNI$EXAMDATE)
}

# ### -------- Change 3y ---------
# ## ADNICDR Follow-up at most 3 years
# {# Step 1: Filter ADNICDR to keep only RIDs present in MasterADNI
# ADNICDRFU3y <- ADNICDR %>%
#   filter(RID %in% MasterADNI$RID)
# 
# # Step 2: Create lookup vectors for EXAMDATE and CDRdate
# exam_lookup <- setNames(MasterADNI$EXAMDATE, MasterADNI$RID)
# cdr_lookup <- setNames(MasterADNI$CDRdate, MasterADNI$RID)
# 
# # Step 3: Filter rows where VISDATE is more than 90 days after both EXAMDATE and CDRdate,
# # and at most 3 years (365*3 days) after EXAMDATE
# ADNICDRFU3y <- ADNICDRFU3y %>%
#   filter(
#     VISDATE > exam_lookup[as.character(RID)] + 90,
#     VISDATE > cdr_lookup[as.character(RID)] + 90,
#     VISDATE <= exam_lookup[as.character(RID)] + (365 * 3))
# }
# 
# {## Change and Change date
# 
#   compute_change <- function(rid, cdsob_value) {
#     subset_cdr <- ADNICDRFU3y %>% filter(RID == rid)
# 
#     if (nrow(subset_cdr) == 0) {
#       return(data.frame(Change3y = 9, Change_date3y = NA))
#     }
# 
#     if (cdsob_value >= max(subset_cdr$CDRSB, na.rm = TRUE)) {
#       change <- 0
#       change_date <- max(subset_cdr$VISDATE, na.rm = TRUE)
#     } else {
#       change <- 1
#       filtered <- subset_cdr %>%
#         filter(CDRSB > cdsob_value) %>%
#         arrange(VISDATE)
#       change_date <- filtered$VISDATE[1]
#     }
# 
#     return(data.frame(Change3y = change, Change_date3y = change_date))
#   }
# 
#   # Apply the function row-wise
#   MasterADNI <- MasterADNI %>%
#     rowwise() %>%
#     mutate(temp = list(compute_change(RID, CDRSB))) %>%
#     unnest(cols = c(temp), names_sep = "_") %>%
#     ungroup() %>%
#     rename(
#       Change3y = temp_Change3y,
#       Change_date3y = temp_Change_date3y
#     )
# 
#   # Compute ChangeInterval
#   MasterADNI$ChangeInterval3y <- as.numeric(MasterADNI$Change_date3y - MasterADNI$EXAMDATE)
# }


### -------- Change 6y ---------
## ADNICDR Follow-up at most 6 years 
{ #Remove columns
  MasterADNI$ChangeInterval6y <- NULL
  MasterADNI$Change6y <- NULL
  MasterADNI$Change_date6y <- NULL
  
  # Step 1: Filter ADNICDR to keep only RIDs present in MasterADNI
  ADNICDRFU6y <- ADNICDR %>%
    filter(RID %in% MasterADNI$RID)
  
  # Step 2: Create lookup vectors for EXAMDATE and CDRdate
  exam_lookup <- setNames(MasterADNI$EXAMDATE, MasterADNI$RID)
  cdr_lookup <- setNames(MasterADNI$CDRdate, MasterADNI$RID)
  
  # Step 3: Filter rows where VISDATE is more than 90 days after both EXAMDATE and CDRdate,
  # and at most 3 years (365*3 days) after EXAMDATE
  ADNICDRFU6y <- ADNICDRFU6y %>%
    filter(
      VISDATE > exam_lookup[as.character(RID)] + (365 * 0.5),
      VISDATE > cdr_lookup[as.character(RID)] + (365 * 0.5),
      VISDATE <= exam_lookup[as.character(RID)] + (365 * 6))
}

{## Change and Change date 6y
  
  compute_change <- function(rid, cdsob_value) {
    subset_cdr <- ADNICDRFU6y %>% filter(RID == rid)
    
    if (nrow(subset_cdr) == 0) {
      return(data.frame(Change6y = 9, Change_date6y = NA))
    }
    
    if (cdsob_value >= max(subset_cdr$CDRSB, na.rm = TRUE)) {
      change <- 0
      change_date <- max(subset_cdr$VISDATE, na.rm = TRUE)
    } else {
      change <- 1
      filtered <- subset_cdr %>%
        filter(CDRSB > cdsob_value) %>%
        arrange(VISDATE)
      change_date <- filtered$VISDATE[1]
    }
    
    return(data.frame(Change6y = change, Change_date6y = change_date))
  }
  
  # Apply the function row-wise
  MasterADNI <- MasterADNI %>%
    rowwise() %>%
    mutate(temp = list(compute_change(RID, CDRSB))) %>%
    unnest(cols = c(temp), names_sep = "_") %>%
    ungroup() %>%
    rename(
      Change6y = temp_Change6y,
      Change_date6y = temp_Change_date6y
    )
  
  # Compute ChangeInterval
  MasterADNI$ChangeInterval6y <- as.numeric(MasterADNI$Change_date6y - MasterADNI$EXAMDATE)
}

##AgeTau
{# Default day "01" to each PTDOB entry
ADNIDEM$PTDOB <- paste0("01/", ADNIDEM$PTDOB)  # Now it's "01/MM/YYYY"

# Convert to Date format
ADNIDEM$PTDOB <- as.Date(ADNIDEM$PTDOB, format = "%d/%m/%Y")

# Ensure RID is character
MasterADNI$RID <- as.character(MasterADNI$RID)
ADNIDEM$RID <- as.character(ADNIDEM$RID)

# Create lookup vector
dob_lookup <- setNames(ADNIDEM$PTDOB, ADNIDEM$RID)

# Calculate age
MasterADNI$Age_tau <- as.numeric(difftime(
  MasterADNI$EXAMDATE,
  dob_lookup[MasterADNI$RID],
  units = "days"
)) / 365
}

##ABpositive
MasterADNI <- MasterADNI %>%
  mutate(ABpositive = case_when(
    is.na(Cents) ~ 9,
    Cents >= 20 ~ 1,
    Cents < 20 ~ 0
  ))

### ---------- TauPET --------- 
# Dates are in Date format
ADNIpettau <- ADNIpettau %>%
  mutate(PHC_SCANDATE = as.Date(PHC_SCANDATE))

# Function to find closest PHC_SCANDATE
find_closest_tau <- function(rid, exam_date) {
  tau_subset <- ADNIpettau %>% filter(RID == rid)
  
  if (nrow(tau_subset) == 0) {
    return(tibble(Tau_pet_date = NA, TauSUVR = NA)) 
  }
  
  tau_subset <- tau_subset %>%
    mutate(diff = abs(as.numeric(PHC_SCANDATE - exam_date))) %>%
    slice_min(order_by = diff, n = 1)
  
  return(tibble(Tau_pet_date = tau_subset$PHC_SCANDATE,
                TauSUVR = tau_subset$CTX_ENTORHINAL_SUVR))
}

# Apply the function to each row in MasterADNI
MasterADNI <- MasterADNI %>%
  rowwise() %>%
  mutate(tmp = list(find_closest_tau(RID, EXAMDATE))) %>%
  unnest(cols = c(tmp))

#Tau PET Braak 
# Merge the dataframes by RID and date
merged_df <- merge(
  MasterADNI,
  ADNIpettau,
  by.x = c("RID", "Tau_pet_date"),
  by.y = c("RID", "PHC_SCANDATE"),
  all.x = TRUE
)

# Create the new columns in MasterADNI
{merged_df$TauSUVR12 <- merged_df$B12_SUVR
merged_df$TauSUVR34 <- rowMeans(merged_df[, c("B3_SUVR", "B4_SUVR")], na.rm = TRUE)
merged_df$TauSUVR56 <- rowMeans(merged_df[, c("B5_SUVR", "B6_SUVR")], na.rm = TRUE)
}

# Keep only the original MasterADNI columns plus the new ones
MasterADNI <- merged_df[, c(names(MasterADNI), "TauSUVR12", "TauSUVR34", "TauSUVR56")]

### -------- ptauZ and p_tau positive ------------- 
# Filter the reference group for mean and SD calculation (n=102)
{filtered_ADNImsd <- MasterADNI %>%
    filter(
      CDRSB == 0.0,
      Cents < 12,
      Age_tau >= 60,
      Age_tau <= 71,
      AB_too_late == 0,
      CDR_too_far == 0
    )
  
  # Calculate mean and standard deviation
  ADNI_ptau_m <- mean(filtered_ADNImsd$ptau217, na.rm = TRUE)
  ADNI_ptau_sd <- sd(filtered_ADNImsd$ptau217, na.rm = TRUE)
  
  #ptauZ 
  MasterADNI$ptauZ <- (MasterADNI$ptau217 - ADNI_ptau_m) / ADNI_ptau_sd
  
  #pTau positive 
  MasterADNI <- MasterADNI %>%
    mutate(ptau_positive = ifelse(ptauZ >= 1, 1, 0))
  }

##TauPET Zscore and positivity
# Calculate mean and standard deviation
ADNI_taupet_m <- mean(filtered_ADNImsd$TauSUVR, na.rm = TRUE)
ADNI_taupet_sd <- sd(filtered_ADNImsd$TauSUVR, na.rm = TRUE)

#ptauZ 
MasterADNI$TauPETZ <- (MasterADNI$TauSUVR - ADNI_taupet_m) / ADNI_taupet_sd

#TauPET positive 
MasterADNI <- MasterADNI %>%
  mutate(PET_positive = ifelse(TauPETZ >= 2, 1, 0))

#PET_after_tau
MasterADNI$PET_after_tau <- MasterADNI$Tau_pet_date - MasterADNI$EXAMDATE

#PET_too_far
MasterADNI$PET_too_far <- ifelse(abs(MasterADNI$PET_after_tau) > 365*2, 1, 0)

##Groups
MasterADNI$Group <- with(MasterADNI, ifelse(ABpositive == 1 & ptau_positive == 1, "AB+ pTau+",
                                              ifelse(ABpositive == 1 & ptau_positive == 0, "AB+ pTau-",
                                                     ifelse(ABpositive == 0 & ptau_positive == 0, "AB- pTau-",
                                                            "AB- pTau+"))))  # No NAs expected

##Braak TauPETz
{# Calculate region-specific means and standard deviations
  taupet_m12 <- mean(filtered_ADNImsd$TauSUVR12, na.rm = TRUE)
  taupet_sd12 <- sd(filtered_ADNImsd$TauSUVR12, na.rm = TRUE)
  
  taupet_m34 <- mean(filtered_ADNImsd$TauSUVR34, na.rm = TRUE)
  taupet_sd34 <- sd(filtered_ADNImsd$TauSUVR34, na.rm = TRUE)
  
  taupet_m56 <- mean(filtered_ADNImsd$TauSUVR56, na.rm = TRUE)
  taupet_sd56 <- sd(filtered_ADNImsd$TauSUVR56, na.rm = TRUE)
  
  # Compute Z-scores for each region
  MasterADNI$TauPETZ12 <- (MasterADNI$TauSUVR12 - taupet_m12) / taupet_sd12
  MasterADNI$TauPETZ34 <- (MasterADNI$TauSUVR34 - taupet_m34) / taupet_sd34
  MasterADNI$TauPETZ56 <- (MasterADNI$TauSUVR56 - taupet_m56) / taupet_sd56
  
  # Create PET positivity flags for each region
  MasterADNI <- MasterADNI %>%
    mutate(
      PET_positive12 = ifelse(TauPETZ12 >= 2, 1, 0),
      PET_positive34 = ifelse(TauPETZ34 >= 2, 1, 0),
      PET_positive56 = ifelse(TauPETZ56 >= 2, 1, 0)
    )
}

#Braak staging Z-score >= 2 
MasterADNI$Braak <- with(MasterADNI, ifelse(
  is.na(PET_positive12) | is.na(PET_positive34) | is.na(PET_positive56), NA,
  ifelse(PET_positive12 == 0 & PET_positive34 == 0 & PET_positive56 == 0, 0,
         ifelse(PET_positive12 == 1 & PET_positive34 == 0 & PET_positive56 == 0, 12,
                ifelse(PET_positive12 == 1 & PET_positive34 == 1 & PET_positive56 == 0, 34,
                       ifelse(PET_positive12 == 1 & PET_positive34 == 1 & PET_positive56 == 1, 56, 9)))))
)

### --------- FU Xy ---------------- 
MasterADNI$DateDem <- NULL
MasterADNI$Last_date <- NULL

## ADNICDR Follow-up at most X years 
{# Step 1: Filter ADNICDR to keep only RIDs present in MasterADNI
  ADNICDRFU5y <- ADNICDR %>%
    filter(RID %in% MasterADNI$RID)
  
  # Step 2: Create lookup vectors for EXAMDATE and CDRdate
  exam_lookup <- setNames(MasterADNI$EXAMDATE, MasterADNI$RID)
  cdr_lookup <- setNames(MasterADNI$CDRdate, MasterADNI$RID)
  
  # Step 3: Filter rows where VISDATE is more than 90 days after both EXAMDATE and CDRdate,
  # and at most x years (365*x days) after EXAMDATE
  ADNICDRFU5y <- ADNICDRFU5y %>%
    filter(
      VISDATE > exam_lookup[as.character(RID)] + 90,
      VISDATE > cdr_lookup[as.character(RID)] + 90,
      VISDATE <= exam_lookup[as.character(RID)] + (365 * 4))  # Change X here 
}

##Final Consultation
{ MasterADNI <- MasterADNI %>%
    mutate(RID = as.integer(RID))
  ADNICDR <- ADNICDR %>%
    mutate(RID = as.integer(RID))
  
  # Step 1: Get the latest VISDATE per RID from ADNICDR
  latest_datesADNI <- ADNICDRFU5y %>%   #(for no 5 year restriction, "ADNICDR")
    group_by(RID) %>%
    summarise(Last_date = max(VISDATE, na.rm = TRUE), .groups = "drop")
  
  # Step 2: Join this with MasterADNI to create the Last_date column
  MasterADNI <- MasterADNI %>%
    left_join(latest_datesADNI, by = "RID")}

##TotalFU
MasterADNI <- MasterADNI %>%
  mutate(TotalFU = as.numeric(Last_date - EXAMDATE))

##MMSE Start
{ADNIMMSE <- ADNIMMSE %>%
  mutate(VISDATE = as.Date(VISDATE, format = "%Y-%m-%d"))

MasterADNI <- MasterADNI %>%
  mutate(MMSES = map2_dbl(RID, CDRdate, ~{
    candidates <- ADNIMMSE %>%
      filter(RID == .x, abs(as.numeric(difftime(VISDATE, .y, units = "days"))) <= 90)
    
    if (nrow(candidates) == 0) {
      return(NA_real_)
    } else {
      # Optionally choose the closest date
      closest <- candidates %>%
        slice_min(abs(as.numeric(difftime(VISDATE, .y, units = "days"))), n = 1)
      return(closest$MMSCORE)
    }
  }))
  }

##MMSE Final 
{MasterADNI <- MasterADNI %>%
    mutate(MMSEF = map2_dbl(RID, Last_date, ~{
      candidates <- ADNIMMSE %>%
        filter(RID == .x, abs(as.numeric(difftime(VISDATE, .y, units = "days"))) <= 90)
      
      if (nrow(candidates) == 0) {
        return(NA_real_)
      } else {
        closest <- candidates %>%
          mutate(diff_days = abs(as.numeric(difftime(VISDATE, .y, units = "days")))) %>%
          arrange(diff_days) %>%
          slice(1)  # explicitly take the first row
        return(closest$MMSCORE)
      }
    }))}

##MMSE Variation
MasterADNI$MMSEV <- (MasterADNI$MMSEF - MasterADNI$MMSES)

##CDR Global and SB final
{MasterADNI <- MasterADNI %>%
  mutate(CDRGlobalF = purrr::map2_dbl(RID, Last_date, ~{
    match_row <- which(ADNICDR$RID == .x & ADNICDR$VISDATE == .y)
    if (length(match_row) > 0) ADNICDR$CDGLOBAL[match_row[1]] else NA_real_
  }))

MasterADNI <- MasterADNI %>%
    mutate(CDRSBF = purrr::map2_dbl(RID, Last_date, ~{
      match_row <- which(ADNICDR$RID == .x & ADNICDR$VISDATE == .y)
      if (length(match_row) > 0) ADNICDR$CDRSB[match_row[1]] else NA_real_
    }))
}

##CDRSB Variation
MasterADNI <- MasterADNI %>% mutate(CDRSBV = CDRSBF - CDRSB)

##MCI2DEM
MasterADNI <- MasterADNI %>%
  mutate(MCI2Dem = case_when(
    CDGLOBAL == 0.5 & CDRGlobalF %in% c(0.0, 0.5) ~ 0,
    CDGLOBAL == 0.5 & CDRGlobalF > 0.5 ~ 1,
    CDGLOBAL != 0.5 ~ 9
  ))

##Date of dementia Dx 
{# Step 1: Get the earliest VISDATE where CDGLOBAL >= 1 per RID
earliest_dementia_dates <- ADNICDR %>% 
  filter(CDGLOBAL >= 1) %>%
  group_by(RID) %>%
  summarise(DateDem = min(VISDATE, na.rm = TRUE), .groups = "drop")

# Step 2: Join with MasterADNI
MasterADNI <- MasterADNI %>%
  left_join(earliest_dementia_dates, by = "RID")
}

##Interval from EXAMDate to Dem
MasterADNI <- MasterADNI %>%
  mutate(DemInterval = as.numeric(DateDem - EXAMDATE))

MasterADNI %>% 
  filter(DemInterval > TotalFU) %>% 
  count()

### --------- FU 6y ---------------- 
# Step 1: Get the latest VISDATE per RID from ADNICDR
latest_datesADNI6y <- ADNICDRFU6y %>% 
  group_by(RID) %>%
  summarise(Last_date6y = max(VISDATE, na.rm = TRUE), .groups = "drop")

# Step 2: Join this with MasterADNI to create the Last_date column
MasterADNI <- MasterADNI %>%
  left_join(latest_datesADNI6y, by = "RID")
  
  ##TotalFU6y
  MasterADNI <- MasterADNI %>%
    mutate(TotalFU6y = as.numeric(Last_date6y - EXAMDATE))
  
  ##MMSE Final 
  {MasterADNI <- MasterADNI %>%
      mutate(MMSEF6y = map2_dbl(RID, Last_date6y, ~{
        candidates <- ADNIMMSE %>%
          filter(RID == .x, abs(as.numeric(difftime(VISDATE, .y, units = "days"))) <= 90)
        
        if (nrow(candidates) == 0) {
          return(NA_real_)
        } else {
          closest <- candidates %>%
            mutate(diff_days = abs(as.numeric(difftime(VISDATE, .y, units = "days")))) %>%
            arrange(diff_days) %>%
            slice(1)  # explicitly take the first row
          return(closest$MMSCORE)
        }
      }))}
  
  ##MMSE Variation
  MasterADNI$MMSEV6y <- (MasterADNI$MMSEF6y - MasterADNI$MMSES)
  
  ##CDR Global and SB final
  {MasterADNI <- MasterADNI %>%
      mutate(CDRGlobalF6y = purrr::map2_dbl(RID, Last_date6y, ~{
        match_row <- which(ADNICDR$RID == .x & ADNICDR$VISDATE == .y)
        if (length(match_row) > 0) ADNICDR$CDGLOBAL[match_row[1]] else NA_real_
      }))
    
    MasterADNI <- MasterADNI %>%
      mutate(CDRSBF6y = purrr::map2_dbl(RID, Last_date6y, ~{
        match_row <- which(ADNICDR$RID == .x & ADNICDR$VISDATE == .y)
        if (length(match_row) > 0) ADNICDR$CDRSB[match_row[1]] else NA_real_
      }))
  }
  
  ##CDRSB Variation
  MasterADNI <- MasterADNI %>% mutate(CDRSBV6y = CDRSBF6y - CDRSB)
  

### --------- More Clinical Data -------------

##Gender, Hand & Edu 
{MasterADNI$Gender <- ADNIDEM$PTGENDER[match(MasterADNI$RID, ADNIDEM$RID)]
  MasterADNI$Hand   <- ADNIDEM$PTHAND[match(MasterADNI$RID, ADNIDEM$RID)]
  MasterADNI$Edu    <- ADNIDEM$PTEDUCAT[match(MasterADNI$RID, ADNIDEM$RID)]
  }

#APOE4 
MasterADNI <- MasterADNI %>%
  mutate(APOE = ADNIAPOE$GENOTYPE[match(RID, ADNIAPOE$RID)])

#Race
ADNIDEM$RID <- as.integer(ADNIDEM$RID)

MasterADNI <- MasterADNI %>%
  mutate(PTRACCAT = ADNIDEM$PTRACCAT[match(RID, ADNIDEM$RID)]) %>%
  mutate(Race = case_when(
    PTRACCAT %in% c("-4", "7") ~ NA_integer_,
    PTRACCAT %in% c("1|4", "1|4|5", "1|5", "1|7", "2|4", "2|5", "3|4|5", "4|5", "5|7", "5|8", "6") ~ 6,
    PTRACCAT %in% c("3", "8", "9") ~ 3,
    PTRACCAT == "1" ~ 1,
    PTRACCAT == "2" ~ 2,
    PTRACCAT == "4" ~ 4,
    PTRACCAT == "5" ~ 5,
    PTRACCAT == "" ~ NA_integer_,
    TRUE ~ 9
  ))

MasterADNI <- MasterADNI %>%
  mutate(PTETHCAT = ADNIDEM$PTETHCAT[match(RID, ADNIDEM$RID)]) %>%
  mutate(Hisp = case_when(
    PTETHCAT == "1" ~ 1,
    PTETHCAT == "2" ~ 0,
    PTETHCAT == "3" ~ NA_integer_,
    PTETHCAT == "" ~ NA_integer_,
    TRUE ~ NA_integer_
  ))

### --------- MasterADNI Final -------------
{MasterADNIF <- MasterADNI %>%
  filter(
    AB_too_late == 0,
    CDR_too_far == 0,
    ABpositive %in% c(0, 1),
    ptau_positive %in% c(0, 1),
    Change %in% c(0, 1),
    CDGLOBAL %in% c(0, 0.5, 1)
  )

#RID as numeric
MasterADNIF$RID <- as.numeric(MasterADNIF$RID)

#Rename
MasterADNIF <- MasterADNIF %>%
  rename(
    ID = RID,
    Tau_date = EXAMDATE,
    CDRGlobal = CDGLOBAL
  )

#Remove duplicates 
MasterADNIF <- MasterADNIF %>%
  mutate(.row_order = row_number()) %>%
  group_by(Source, ID) %>%
  arrange(desc(ChangeInterval), .row_order, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  select(-.row_order)
}

### -------- Results --------

#Count ptau+ AB-
sum(MasterADNIF$Group == "AB- pTau+")

#Count
sum(is.na(MasterADNIF$MMSES))

# ##TauPET positivity table
# table(
#   with(MasterADNIF[MasterADNIF$PET_too_far == 0,],
#        ifelse(ABpositive == 1 & ptau_positive == 1, "AB+ pTau+",
#               ifelse(ABpositive == 1 & ptau_positive == 0, "AB+ pTau-",
#                      ifelse(ABpositive == 0 & ptau_positive == 0, "AB- pTau-",
#                             "AB- pTau+")))),
#   MasterADNIF$PET_positive[MasterADNIF$PET_too_far == 0]
# ) |> addmargins()
# 
# #Percentages
# round(
#   prop.table(
#     table(
#       with(MasterADNIF[MasterADNIF$PET_too_far == 0,],
#            ifelse(ABpositive == 1 & ptau_positive == 1, "AB+ pTau+",
#                   ifelse(ABpositive == 1 & ptau_positive == 0, "AB+ pTau-",
#                          ifelse(ABpositive == 0 & ptau_positive == 0, "AB- pTau-",
#                                 "AB- pTau+")))),
#       MasterADNIF$PET_positive[MasterADNIF$PET_too_far == 0]
#     ),
#     margin = 1
#   ) * 100, 1
# )
# 
# mean(MasterADNI$PET_after_tau[MasterADNI$PET_too_far == 1] / 365, na.rm = TRUE)

## CDRSB variation per group
{
  # Calculate mean and standard deviation for each group
  MasterADNIF %>%
    group_by(Group) %>%
    summarise(
      Mean_CDRSBV = mean(CDRSBV, na.rm = TRUE),
      SD_CDRSBV = sd(CDRSBV, na.rm = TRUE)
    ) -> CDRSBV_stats
  
  # Print the summary statistics
  print(CDRSBV_stats)
  
  # Create box plots
  MasterADNIF %>%
    ggplot(aes(x = Group, y = CDRSBV, fill = Group)) +
    geom_boxplot() +
    labs(title = "CDRSBV Distribution by Group", x = "Group", y = "CDRSBV") +
    theme_minimal()
}

## CDRSB variation per year
MasterADNIF <- MasterADNIF %>% mutate(CDRSBY = CDRSBV/(TotalFU/365))

{
  # Calculate mean and standard deviation for each group
  MasterADNIF %>%
    group_by(Group) %>%
    summarise(
      Mean_CDRSBY = mean(CDRSBY, na.rm = TRUE),
      SD_CDRSBY = sd(CDRSBY, na.rm = TRUE)
    ) -> CDRSBY_stats
  
  # Print the summary statistics
  print(CDRSBY_stats)
  
  # Create box plots
  MasterADNIF %>%
    ggplot(aes(x = Group, y = CDRSBY, fill = Group)) +
    geom_boxplot() +
    labs(title = "CDRSBY Distribution by Group", x = "Group", y = "CDRSBV") +
    coord_cartesian(ylim = c(-2, 5)) +
    theme_minimal()
}

## MMSE variation per group
{
  # Calculate mean and standard deviation for each group
  MasterADNIF %>%
    group_by(Group) %>%
    summarise(
      Mean_MMSEV = mean(MMSEV, na.rm = TRUE),
      SD_MMSEV = sd(MMSEV, na.rm = TRUE)
    ) -> MMSEV_stats
  
  # Print the summary statistics
  print(MMSEV_stats)
  
  # Create box plots
  MasterADNIF %>%
    ggplot(aes(x = Group, y = MMSEV, fill = Group)) +
    geom_boxplot() +
    labs(title = "MMSEV Distribution by Group", x = "Group", y = "MMSEV") +
    theme_minimal()
  
}

## CDRSB variation per group
{ # Calculate mean and standard deviation for each group
  MasterADNIF %>%
    group_by(Group) %>%
    summarise(
      Mean_CDRSBV = mean(CDRSBV, na.rm = TRUE),
      SD_CDRSBV = sd(CDRSBV, na.rm = TRUE)
    ) -> CDRSBV_stats
  
  # Print the summary statistics
  print(CDRSBV_stats)
  
  # Create box plots
  MasterADNIF %>%
    ggplot(aes(x = Group, y = CDRSBV, fill = Group)) +
    geom_boxplot() +
    labs(title = "CDRSBV Distribution by Group", x = "Group", y = "CDRSBV") +
    theme_minimal()
}

##MCI2Dem
MasterADNIF %>%
  group_by(Group, MCI2Dem) %>%
  count(name = "Count")

##TotalFU
MasterADNIF %>%
  group_by(Group) %>%
  summarise(mean_TotalFU = mean(TotalFU, na.rm = TRUE))

## CDRSB variation per group
{
  # Calculate mean and standard deviation for each group
  MasterADNIF %>%
    group_by(Group) %>%
    summarise(
      Mean_CDRSBV = mean(CDRSBV, na.rm = TRUE),
      SD_CDRSBV = sd(CDRSBV, na.rm = TRUE)
    ) -> CDRSBV_stats
  
  # Print the summary statistics
  print(CDRSBV_stats)
  
  # Create box plots
  MasterADNIF %>%
    ggplot(aes(x = Group, y = CDRSBV, fill = Group)) +
    geom_boxplot() +
    labs(title = "CDRSBV Distribution by Group", x = "Group", y = "CDRSBV") +
    theme_minimal()
}

### ----------- Tau PET results ------------
table(MasterADNIF$PET_positive)
table(MasterADNIF$PET_too_far)
sum(is.na(MasterADNIF$PET_positive))

##Order Braak 
MasterADNIF <- MasterADNIF |>
  mutate(
    Braak = as.factor(Braak),
    Braak = forcats::fct_relevel(Braak, "0", "12", "34", "56", "9")
  )

## PtauZ per Braak
MasterADNIF %>%
  filter(PET_too_far == 0) %>% 
  count(Braak) %>%
  left_join(
    MasterADNIF %>%
      group_by(Braak) %>%
      summarise(mean_ptauZ = mean(ptauZ, na.rm = TRUE)),
    by = "Braak"
  ) %>%
  left_join(
    MasterADNIF %>%
      filter(PET_too_far == 0) %>% 
      group_by(Braak) %>%
      summarise(mean_Cents = mean(Cents, na.rm = TRUE)),
    by = "Braak"
  ) %>%
  print()

## Box plots PtauZ per Braak
# Box plot
ggplot2::ggplot(MasterADNIF, ggplot2::aes(x = Braak, y = ptauZ)) +
  ggplot2::geom_boxplot(outlier.shape = NA, width = 0.7, fill = "#e0ecf4") +
  ggplot2::geom_jitter(width = 0.15, alpha = 0.5, size = 1, color = "#2b8cbe") +
  ggplot2::stat_summary(
    fun = mean, fun.min = function(z) mean(z) - 1.96*stats::sd(z)/sqrt(length(z)),
    fun.max = function(z) mean(z) + 1.96*stats::sd(z)/sqrt(length(z)),
    geom = "errorbar", width = 0.25, color = "#253494", linewidth = 0.7
  ) +
  ggplot2::stat_summary(fun = mean, geom = "point", color = "#253494", size = 2) +
  ggplot2::labs(
    x = "Braak stage/group",
    y = "pTau (Z-score)",
    title = "ptauZ by Braak (mean ± ~95% CI)"
  ) +
  ggplot2::theme_minimal(base_size = 12)


##Wilcoxon ptauZ
df_braak <- MasterADNIF %>%
  mutate(Braak = as.character(Braak)) %>%
  filter(Braak %in% c("12", "34", "56")) %>%
  mutate(Braak = factor(Braak, levels = c("12", "34", "56")))

# Function to compute Wilcoxon p-value for a pair of Braak groups
get_p_wilcox <- function(df, g1, g2) {
  sub <- df %>%
    filter(Braak %in% c(g1, g2)) %>%
    # remove missing ptauZ
    filter(!is.na(ptauZ)) %>%
    droplevels()
  
  # Guard against insufficient data
  if (nrow(sub) == 0 || length(unique(sub$Braak)) < 2) return(NA_real_)
  
  # Mann–Whitney (Wilcoxon rank-sum) test
  wilcox.test(ptauZ ~ Braak, data = sub, exact = FALSE)$p.value
}

# All pairwise comparisons among 12, 34, 56
pairs <- combn(c("12", "34", "56"), 2, simplify = FALSE)

# Compute p-values and simple multiple-testing adjustments
res <- tibble::tibble(
  group1 = vapply(pairs, `[`, character(1), 1),
  group2 = vapply(pairs, `[`, character(1), 2)
) %>%
  mutate(
    p = unlist(Map(function(g1, g2) get_p_wilcox(df_braak, g1, g2), group1, group2)),
    p_bonferroni = pmin(p * 3, 1),          # 3 pairwise tests
    p_holm = p.adjust(p, method = "holm")    # Holm–Bonferroni
  )

res

### ----  KM CURVES ----
##KM ADNI
{# Define the groups you want to include
groups_to_include <- c("AB+ pTau+", "AB+ pTau-", "AB- pTau-")

# Create a filtered version for plotting without altering MasterADNIF
MasterADNIF_plot <- subset(MasterADNIF, Group %in% groups_to_include)

# Ensure the factor levels are set correctly for plotting
MasterADNIF_plot$Group <- factor(MasterADNIF_plot$Group, levels = groups_to_include)

# Create survival object
surv_obj <- Surv(time = MasterADNIF_plot$ChangeInterval / 365, event = MasterADNIF_plot$Change)

# Fit survival curves
fit <- survfit(surv_obj ~ Group, data = MasterADNIF_plot)

# Plot Kaplan-Meier curve
ggsurvplot(fit,
           data = MasterADNIF_plot,
           pval = TRUE,
           conf.int = TRUE,
           risk.table = TRUE,
           ggtheme = theme_minimal(),
           palette = c("#D55E00", "#009E73", "#0072B2"),
           legend.labs = groups_to_include,
           title = "ADNI All",
           xlab = "Time (years)",
           xlim = c(0, 5),
           break.time.by = 1,
           risk.table.height = 0.3,
           surv.plot.height = 0.7)

# Perform pairwise log-rank tests
pairwise_survdiff(
  Surv(time = ChangeInterval / 365, event = Change) ~ Group,
  data = MasterADNIF_plot
)
}

##KM ADNI CI
{# Define the groups you want to include
  groups_to_include <- c("AB+ pTau+", "AB+ pTau-", "AB- pTau-")

  # Create a filtered version for plotting without altering MasterADNIF
  MasterADNIF_plot <- subset(MasterADNIF, Group %in% groups_to_include & CDRSB > 0)

  # Ensure the factor levels are set correctly for plotting
  MasterADNIF_plot$Group <- factor(MasterADNIF_plot$Group, levels = groups_to_include)

  # Create survival object
  surv_obj <- Surv(time = MasterADNIF_plot$ChangeInterval / 365, event = MasterADNIF_plot$Change)

  # Fit survival curves
  fit <- survfit(surv_obj ~ Group, data = MasterADNIF_plot)

  # Plot Kaplan-Meier curve
  print(ggsurvplot(fit,
             data = MasterADNIF_plot,
             pval = TRUE,
             conf.int = TRUE,
             risk.table = TRUE,
             ggtheme = theme_minimal(),
             palette = c("#D55E00", "#009E73", "#0072B2"),
             legend.labs = groups_to_include,
             title = "ADNI CI",
             xlab = "Time (years)",
             xlim = c(0, 5),
             break.time.by = 1,
             risk.table.height = 0.3,
             surv.plot.height = 0.7))

  # Perform pairwise log-rank tests
  pairwise_survdiff(
    Surv(time = ChangeInterval / 365, event = Change) ~ Group,
    data = MasterADNIF_plot)

}

##KM ADNI CU
{# Define the groups you want to include
  groups_to_include <- c("AB+ pTau+", "AB+ pTau-", "AB- pTau-")

  # Create a filtered version for plotting without altering MasterADNIF
  MasterADNIF_plot <- subset(MasterADNIF, Group %in% groups_to_include & CDRSB == 0)

  # Ensure the factor levels are set correctly for plotting
  MasterADNIF_plot$Group <- factor(MasterADNIF_plot$Group, levels = groups_to_include)

  # Create survival object
  surv_obj <- Surv(time = MasterADNIF_plot$ChangeInterval / 365, event = MasterADNIF_plot$Change)

  # Fit survival curves
  fit <- survfit(surv_obj ~ Group, data = MasterADNIF_plot)

  # Plot Kaplan-Meier curve
  print(ggsurvplot(fit,
                   data = MasterADNIF_plot,
                   pval = TRUE,
                   conf.int = TRUE,
                   risk.table = TRUE,
                   ggtheme = theme_minimal(),
                   palette = c("#D55E00", "#009E73", "#0072B2"),
                   legend.labs = groups_to_include,
                   title = "ADNI CU",
                   xlab = "Time (years)",
                   xlim = c(0, 5),
                   break.time.by = 1,
                   risk.table.height = 0.3,
                   surv.plot.height = 0.7))

  # Perform pairwise log-rank tests
  pairwise_survdiff(
    Surv(time = ChangeInterval / 365, event = Change) ~ Group,
    data = MasterADNIF_plot
  )
}

sum(MasterADNIF$Group == "AB- pTau+" & MasterADNIF$CDRSB == 0)
sum(MasterADNIF$Group == "AB- pTau+" & MasterADNIF$CDRSB > 0)

##KM by BRAAK in Tau PET
{# Create survival object
  surv_obj <- Surv(time = MasterADNIF$ChangeInterval / 365, event = MasterADNIF$Change)

  # Reshape data to long format for plotting overlapping groups
  MasterADNIF_long <- MasterADNIF %>%
    select(ChangeInterval, Change, PET_positive12, PET_positive34, PET_positive56) %>%
    mutate(TimeYears = ChangeInterval / 365) %>%
    pivot_longer(cols = starts_with("PET_positive"),
                 names_to = "PET_Group",
                 values_to = "Positive") %>%
    filter(Positive == 1)

  # Create survival object for long format
  surv_obj_long <- Surv(time = MasterADNIF_long$TimeYears, event = MasterADNIF_long$Change)

  # Fit survival curves
  fit <- survfit(surv_obj_long ~ PET_Group, data = MasterADNIF_long)

  # Plot Kaplan-Meier curves
  ggsurvplot(fit,
             data = MasterADNIF_long,
             pval = TRUE,
             conf.int = TRUE,
             risk.table = TRUE,
             ggtheme = theme_minimal(),
             palette = c("#D55E00", "#009E73", "#0072B2"),
             legend.title = "PET Group",
             legend.labs = c("PET_positive12", "PET_positive34", "PET_positive56"),
             title = "Kaplan-Meier Survival Curves for PET Groups (Overlapping Allowed)",
             xlab = "Time (years)",
             xlim = c(0, 5),
             break.time.by = 1,
             risk.table.height = 0.3,
             surv.plot.height = 0.7)
}


## KM ADNI for PET-positive patients only (excluding AB- pTau-)
{
  # Define the groups you want to include
  groups_to_include <- c("AB+ pTau+", "AB+ pTau-")  # Removed "AB- pTau-"

  # Filter for PET_positive == 1 and selected groups
  MasterADNIF_plot <- subset(MasterADNIF,
                             Group %in% groups_to_include & PET_positive == 1)

  # Ensure the factor levels are set correctly for plotting
  MasterADNIF_plot$Group <- factor(MasterADNIF_plot$Group, levels = groups_to_include)

  # Create survival object
  surv_obj <- Surv(time = MasterADNIF_plot$ChangeInterval / 365,
                   event = MasterADNIF_plot$Change)

  # Fit survival curves
  fit <- survfit(surv_obj ~ Group, data = MasterADNIF_plot)

  # Plot Kaplan-Meier curve
  ggsurvplot(fit,
             data = MasterADNIF_plot,
             pval = TRUE,
             conf.int = TRUE,
             risk.table = TRUE,
             ggtheme = theme_minimal(),
             palette = c("#D55E00", "#009E73"),
             legend.labs = groups_to_include,
             title = "Kaplan-Meier ADNI (ADNI All Tau and Amyloid PET+)",
             xlab = "Time (years)",
             xlim = c(0, 5),
             break.time.by = 1,
             risk.table.height = 0.3,
             surv.plot.height = 0.7)
}

##KM Braak
# Define the Braak groups you want to include
braak_groups <- c(0, 12, 34, 56, 9)

# Filter the dataset to include only those Braak groups
MasterADNIF_plot <- subset(MasterADNIF, Braak %in% braak_groups)

# Convert Braak to a factor for plotting
MasterADNIF_plot$Braak <- factor(MasterADNIF_plot$Braak, levels = braak_groups)

# Create survival object
surv_obj <- Surv(time = MasterADNIF_plot$ChangeInterval / 365,
                 event = MasterADNIF_plot$Change)

# Fit survival curves
fit <- survfit(surv_obj ~ Braak, data = MasterADNIF_plot)

# Plot Kaplan-Meier curve
ggsurvplot(fit,
           data = MasterADNIF_plot,
           pval = TRUE,
           conf.int = TRUE,
           risk.table = TRUE,
           ggtheme = theme_minimal(),
           palette = "Dark2",
           legend.labs = as.character(braak_groups),
           title = "Kaplan-Meier Curve by Braak Stage",
           xlab = "Time (years)",
           xlim = c(0, 5),
           break.time.by = 1,
           risk.table.height = 0.3,
           surv.plot.height = 0.7)

##KM MCI2DEM
{km_fit <- survfit(
  Surv(
    time = if_else(MCI2Dem == 1, DemInterval, TotalFU),
    event = MCI2Dem
  ) ~ Group,
  data = MasterADNIF %>% filter(CDRGlobal == 0.5)
)

  ggsurvplot(
    km_fit,
    data = MasterADNIF %>% filter(CDRGlobal == 0.5),
    risk.table = TRUE,
    pval = TRUE,
    conf.int = TRUE,
    legend.title = "Group",
    legend.labs = levels(factor(MasterADNIF$Group)),
    xlab = "Time",
    ylab = "Survival Probability",
    title = "Kaplan-Meier Curve by Group (CDRGlobal == 0.5)"
  )
}

##Cox MCI2DEM
{# Fit Cox model
  cox_model <- coxph(
    Surv(
      time = if_else(MCI2Dem == 1, DemInterval, TotalFU),
      event = MCI2Dem
    ) ~ Group,
    data = MasterADNIF %>% filter(CDRGlobal == 0.5)
  )

  # Tidy the model output
  cox_summary <- tidy(cox_model, exponentiate = TRUE, conf.int = TRUE)

  print(cox_summary)


  # Forest plot
  ggplot(cox_summary, aes(x = estimate, y = term)) +
    geom_point(size = 3) +
    geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
    labs(
      title = "Forest Plot of Cox Hazard Ratios",
      x = "Hazard Ratio (HR)",
      y = "Group"
    ) +
    theme_minimal()
  }


### ---------- C-index ---------------

#Drop Change not 0 or 1
MasterADNISurvCI <- MasterADNIF %>%
  filter(Change6y %in% c(0, 1)) %>%
  filter(CDRSB > 0)

# Base model (Centiloid + covariates; stratified by Source)
fit_ADNIC <- survival::coxph(
  survival::Surv(ChangeInterval6y, Change6y) ~
    Cents + Age_tau + Gender + Edu,
  data = MasterADNISurvCI,
  x = TRUE
)

# Augmented model (+ p-tau217)
fit_ADNICT <- survival::coxph(
  survival::Surv(ChangeInterval6y, Change6y) ~
    Cents + ptau217 + Age_tau + Gender + Edu,
  data = MasterADNISurvCI,
  x = TRUE
)

# Linear predictors
lp_ADNIC <- predict(fit_ADNIC, type = "lp")
lp_ADNICT <- predict(fit_ADNICT, type = "lp")

# Paired comparison of correlated C-indices
ccADNI <- compareC::compareC(
  timeX   = MasterADNISurvCI$ChangeInterval6y,
  statusX = MasterADNISurvCI$Change6y,
  scoreY  = -lp_ADNICT,  # NEW first => delta = NEW - OLD
  scoreZ  = -lp_ADNIC
)

delta_cADNI  <- ccADNI$est.diff_c
se_deltaADNI <- sqrt(ccADNI$est.vardiff_c)
ci_deltaADNI <- delta_cADNI + c(-1, 1) * 1.96 * se_deltaADNI

list(
  c_new = ccADNI$est.c[1],
  c_old = ccADNI$est.c[2],
  delta_c = delta_cADNI,
  ci_low = ci_deltaADNI[1],
  ci_high = ci_deltaADNI[2],
  p_value = ccADNI$pval
)

###----------- CHECKS -----
length(unique(ADNIptau$RID)) #(n = 1303)

length(unique(ADNIptau2$RID)) #(n = 407)

length(setdiff(unique(ADNIptau2$RID), unique(ADNIptau$RID))) #(n = 248)

unique(ADNIptau2$TESTNAME)
unique(ADNIptau2$INSTRUMENTID)

sum(MasterADNI$AB_too_late == 1, na.rm = TRUE)

sum(MasterADNI$Change == 1, rm.na = TRUE)
sum(MasterADNI$CDR_too_far == 1, rm.na = TRUE)

max(MasterADNI$ChangeInterval6y/365, na.rm = T)
table(MasterADNI$Change6y)
table(MasterADNI$Change)

#Normality in control group ptau217
shapiro.test(filtered_ADNImsd$ptau217)

hist(
  filtered_ADNImsd$ptau217,
  breaks = seq(0.03, 1.31, by = 0.02)
)

hist(
  MasterADNI$ptau217,
  breaks = seq(0.03, 3.3, by = 0.02)
)


range(filtered_ADNImsd$ptau217)
range(MasterADNI$ptau217)

##AB PET tracer
ADNIAB %>%
  semi_join(
    MasterADNIF %>%
      filter(!is.na(ABdate)) %>%
      distinct(ID, ABdate),
    by = c("RID" = "ID", "PHC_SCANDATE" = "ABdate")
  ) %>%
  count(PHC_TRACER, sort = TRUE)

##AB PET tracer final
ADNIAB %>%
  semi_join(
    MasterADNIF %>%
      filter(
        !is.na(ABdate),
        !(CDRGlobal %in% c(2.0, 3.0)),
        Age_tau >= 60,
        Age_tau <= 80,
        ChangeInterval6y >= (0.75 * 365)
      ) %>%
      distinct(ID, ABdate),
    by = c("RID" = "ID", "PHC_SCANDATE" = "ABdate")
  ) %>%
  count(PHC_TRACER, sort = TRUE)
