# helper information list for UIs on the PPP-COMPUTE

### helper information for the sidebar
# Virus Selection UIs; The UI logic below
#   |-viral_family
#       |-virus
virus_help_list <- list(
  viral_family = "", # Leave empty if no helper message is needed.
  virus = ""
)
# Drug and Pharmacokinetic Parameters UIs; The UI logic below
#   |-drug_selection
#   |-administration
#   |    | (if oral selected)
#   |    |-absorption
#   |    |-bioavailability
#   |-partition_site
#   |-model_switch
#     |     | (if model switch on)
#     |     |-model_selection
#     |
#     | (if model switch off)
#     |-clearance
#     |-volume_of_distribution
#     |-protein_binding
pk_help_list <- list(
  drug_selection = "", # Leave empty if no helper message is needed.
  model_switch = "Choose to use the population pharmacokinetic models for the selected drug.", # Switch to use popPK model or not
  model_selection = "", # Select a popPK model
  administration = "", 
  absorption = "", # For oral only
  bioavailability = "", # For oral only
  clearance = "The whole‑body elimination rate of the selected drug is reported for a standard patient profile",
  volume_of_distribution = "The extent of the selected drug partitions into extravascular compartmental sites vs. remaining in the plasma compartment.",
<<<<<<< HEAD
  protein_binding = "The reversible attachment proportion of the selected drug to proteins in the plasma. Free drug is calculated as 100 - Protein Binding (%).",
  partition_site = "The available compartmental sites. The drug concentration of each site is scaled by its partition coefficient."
=======
  protein_binding = "Free drug is calculated as 100 - Protein Binding (%). Coming from Mamada.",
  partition_site = "The drug concentration of each site is scaled by its partition coefficient, according to the method from xxx."
>>>>>>> 49c3c88c088bc17869ee66699cb4de08a1580890
)
# Pharmacodynamics UIs; The UI logic below
#   |-evaluation_method
#       |    | (if PTA selected)
#       |    |-target_threshold
#       |    |-target_EC
#       |
#       | (if mechanistic selected)
#       |-viral_dynamics_model
#       |-initial_virus_number
#       |-initial_cell_number
#       |-reference_viral_load
pd_help_list <- list(
  evaluation_method = "",
  target_threshold = "",
  target_EC = "",
  viral_dynamics_model = "",
  initial_virus_number = "",
  initial_cell_number = "",
  reference_viral_load = ""
)
# Treatment UIs; The UI logic below
#   |-treatment_drug
#   |-loading_dose
#   |-maintenance_dose
#   |-duration
#   |-intervals
treatment_help_list <- list(
  treatment_drug = "",
  loading_dose = "",
  maintenance_dose = "",
  duration = "",
  intervals = ""
)
# Covariate UIs; The UI logic below; Check Anne-Grete's Excel form.
#   |-body_weight
covariate_help_list <- list(
  body_weight = "Patient body weight is incorporated as a covariate to adjust pharmacokinetic (PK) simulations. When using weight-based dosing weight is used to calculate the absolute dose."
)

### helper information for the output
# PK/PD Simulation
pkpd_helper_list <- list(
  summary_pta_plot = "",
  summary_pta_table = "",
  pk_summary_table = "",
  pta_table = "",
  pta_plot = "",
  pta_ecplot = "",
  viral_table = "",
  viral_plot = ""
)
# Clinical Trial Simulation
ct_helper_list <- list(
  ct_vpc_plot = "",
  ct_samplesize_summary = "",
  ct_samplesize_result = "",
  ct_power_summary = "",
  ct_power_result = ""
)