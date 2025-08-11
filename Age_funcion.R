# Age categorization into decade groups using custom function
# Add this code after line where you create full_metadata$Age

cat("\n=== CATEGORIZING AGE INTO GROUPS ===\n")

# Custom function for age group creation
create_age_groups <- function(age) {
  case_when(
    age <= 39 ~ "below_40",
    age >= 40 & age <= 59 ~ "above_40",
    age >= 60 ~ "above_60",
    TRUE ~ "Unknown"
  )
}

# Apply the function to create age groups
full_metadata$Age_Group <- factor(create_age_groups(full_metadata$Demography_Age))

# Display the results
cat("Age group distribution:\n")
print(table(full_metadata$Age_Group, useNA = "ifany"))

# Cross-tabulation with Disease and Sex
cat("\nAge groups by Disease and Sex:\n")
print(table(full_metadata$Disease, full_metadata$Age_Group, full_metadata$Sex))

# Set reference level for the age group (choose the most common group or youngest)
# You can modify this based on your analysis needs
full_metadata$Age_Group <- relevel(full_metadata$Age_Group, ref = "below_40")  # or whatever makes sense

cat("✓ Age categorization complete\n")
