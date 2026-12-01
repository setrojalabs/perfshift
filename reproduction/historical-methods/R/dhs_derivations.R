# Pure harmonization functions extracted from the frozen previous study.
# Entry points: build_registry and derive_analysis_variables.
# No prior model fitting, installations or output statements are executed.

RAW_CANDIDATES <- list(caseid = c("caseid"), birth_index = c("bidx"), interview_cmc = c("v008"), interview_cdc = c("v008a"), 
    maternal_dob_cmc = c("v011"), child_birth_cmc = c("b3"), child_birth_cdc = c("b18"), child_alive = c("b5"), 
    age_death_3digit = c("b6"), age_death_months = c("b7"), months_since_birth = c("b19"), birth_order = c("bord"), 
    twin_code = c("b0"), child_sex = c("b4"), preceding_interval = c("b11"), birthweight = c("m19"), 
    birthweight_source = c("m19a", "m91a"), cesarean = c("m17"), place_delivery = c("m15"), attendant_doctor = c("m3a"), 
    attendant_nurse_midwife = c("m3b"), attendant_aux_midwife = c("m3c"), pregnancy_duration = c("p20", 
        "b21", "b20"), skin_to_skin = c("m77"), breastfeeding_counselling = c("m78d"), breastfeeding_observed = c("m78e"), 
    education_interview = c("v106"), wealth_interview = c("v190"), residence_interview = c("v025", "v102"), 
    region_interview = c("v024", "v101"), bmi_interview = c("v445"), weight = c("v005"), psu = c("v021", 
        "v001"), strata = c("v022", "v023"))

build_registry <- function(data, year) {
    purrr::imap_dfr(RAW_CANDIDATES, function(candidates, concept) {
        resolved <- resolve_first_variable(data, candidates, required = concept %in% c("child_birth_cmc", 
            "child_alive", "age_death_3digit", "age_death_months", "birth_order", "weight", "psu", "strata"), 
            concept = concept)
        if (is.na(resolved)) {
            return(tibble::tibble(survey_year = year, concept = concept, resolved_variable = NA_character_, 
                variable_label = NA_character_, storage_class = NA_character_, n = nrow(data), n_missing = NA_integer_, 
                pct_missing = NA_real_))
        }
        x <- data[[resolved]]
        tibble::tibble(survey_year = year, concept = concept, resolved_variable = resolved, variable_label = get_variable_label(x), 
            storage_class = paste(class(x), collapse = "/"), n = nrow(data), n_missing = sum(is.na(x)), 
            pct_missing = mean(is.na(x)))
    })
}

derive_analysis_variables <- function(data, registry, year) {
    getv <- function(concept) registry$resolved_variable[registry$concept == concept][1]
    v_weight <- getv("weight")
    v_psu <- getv("psu")
    v_strata <- getv("strata")
    v_geo <- getv("region_interview")
    v_caseid <- getv("caseid")
    v_bidx <- getv("birth_index")
    v_v008 <- getv("interview_cmc")
    v_v008a <- getv("interview_cdc")
    v_v011 <- getv("maternal_dob_cmc")
    v_b3 <- getv("child_birth_cmc")
    v_b18 <- getv("child_birth_cdc")
    v_b19 <- getv("months_since_birth")
    v_b5 <- getv("child_alive")
    v_b6 <- getv("age_death_3digit")
    v_b7 <- getv("age_death_months")
    v_bord <- getv("birth_order")
    v_b0 <- getv("twin_code")
    v_b4 <- getv("child_sex")
    v_b11 <- getv("preceding_interval")
    v_m19 <- getv("birthweight")
    v_m19a <- getv("birthweight_source")
    v_m17 <- getv("cesarean")
    v_m15 <- getv("place_delivery")
    v_m3a <- getv("attendant_doctor")
    v_m3b <- getv("attendant_nurse_midwife")
    v_m3c <- getv("attendant_aux_midwife")
    v_gest <- getv("pregnancy_duration")
    v_m77 <- getv("skin_to_skin")
    v_m78d <- getv("breastfeeding_counselling")
    v_m78e <- getv("breastfeeding_observed")
    v_edu <- getv("education_interview")
    v_wealth <- getv("wealth_interview")
    v_residence <- getv("residence_interview")
    v_bmi <- getv("bmi_interview")
    weight <- numeric_raw(data, v_weight)/1e+06
    psu <- numeric_raw(data, v_psu)
    strata <- numeric_raw(data, v_strata)
    interview_cmc <- numeric_raw(data, v_v008)
    interview_cdc <- numeric_raw(data, v_v008a)
    maternal_dob_cmc <- numeric_raw(data, v_v011)
    child_birth_cmc <- numeric_raw(data, v_b3)
    child_birth_cdc <- numeric_raw(data, v_b18)
    months_since_birth_raw <- numeric_raw(data, v_b19)
    months_since_birth <- dplyr::case_when(is.finite(months_since_birth_raw) ~ months_since_birth_raw, 
        is.finite(interview_cdc) & is.finite(child_birth_cdc) ~ floor((interview_cdc - child_birth_cdc)/30.4375), 
        is.finite(interview_cmc) & is.finite(child_birth_cmc) ~ interview_cmc - child_birth_cmc, TRUE ~ 
            NA_real_)
    followup_days <- dplyr::case_when(is.finite(interview_cdc) & is.finite(child_birth_cdc) ~ interview_cdc - 
        child_birth_cdc, is.finite(months_since_birth) & months_since_birth >= 1 ~ months_since_birth * 
        30.4375, TRUE ~ NA_real_)
    alive <- numeric_raw(data, v_b5)
    b6 <- numeric_raw(data, v_b6)
    b7 <- numeric_raw(data, v_b7)
    birth_order <- numeric_raw(data, v_bord)
    twin_code <- numeric_raw(data, v_b0)
    sex_code <- numeric_raw(data, v_b4)
    preceding_interval <- numeric_raw(data, v_b11)
    preceding_interval[!is.na(preceding_interval) & (preceding_interval <= 0 | preceding_interval > 240)] <- NA_real_
    maternal_age_birth <- (child_birth_cmc - maternal_dob_cmc)/12
    maternal_age_birth[!is.na(maternal_age_birth) & (maternal_age_birth < 10 | maternal_age_birth > 55)] <- NA_real_
    parity_birth_num <- birth_order
    parity_birth_num[!is.na(parity_birth_num) & (parity_birth_num < 1 | parity_birth_num > 20)] <- NA_real_
    has_previous_birth <- ifelse(is.finite(parity_birth_num), ifelse(parity_birth_num > 1, "Yes", "No"), 
        NA_character_)
    preceding_interval_months <- ifelse(has_previous_birth == "Yes", preceding_interval, NA_real_)
    child_sex <- dplyr::case_when(sex_code == 1 ~ "Male", sex_code == 2 ~ "Female", TRUE ~ NA_character_)
    multiple_birth <- dplyr::case_when(twin_code == 0 ~ "No", twin_code > 0 & twin_code < 9 ~ "Yes", 
        TRUE ~ NA_character_)
    birthweight_kg <- decode_birthweight_kg(numeric_raw(data, v_m19))
    pregnancy_duration_weeks <- decode_pregnancy_duration_weeks(numeric_raw(data, v_gest))
    csection <- clean_yes_no(numeric_raw(data, v_m17))
    facility_delivery <- derive_delivery_facility(numeric_raw(data, v_m15))
    skilled_attendance <- derive_skilled_attendance(numeric_raw(data, v_m3a), numeric_raw(data, v_m3b), 
        numeric_raw(data, v_m3c))
    skin_to_skin <- clean_yes_no(numeric_raw(data, v_m77))
    breastfeeding_counselling <- clean_yes_no(numeric_raw(data, v_m78d))
    breastfeeding_observed <- clean_yes_no(numeric_raw(data, v_m78e))
    bmi_interview <- numeric_raw(data, v_bmi)/100
    bmi_interview[!is.na(bmi_interview) & (bmi_interview < 10 | bmi_interview > 80)] <- NA_real_
    birth_index <- numeric_raw(data, v_bidx)
    caseid <- character_raw(data, v_caseid)
    if (all(is.na(caseid))) 
        caseid <- as.character(seq_len(nrow(data)))
    if (all(is.na(birth_index))) 
        birth_index <- ave(seq_len(nrow(data)), caseid, FUN = seq_along)
    geography <- character_raw(data, v_geo)
    geography[is.na(geography) | geography == ""] <- "Unknown"
    out <- tibble::tibble(survey_year = year, caseid = caseid, birth_index = birth_index, birth_id = paste(caseid, 
        birth_index, sep = "::"), weight = weight, psu = psu, strata = strata, geography = factor(geography), 
        months_since_birth = months_since_birth, followup_days = followup_days, neonatal_death = derive_neonatal_outcome_days(alive, 
            b6, b7, followup_days), neonatal_death_month0 = derive_neonatal_outcome_month0(alive, b7, 
            followup_days), maternal_age_birth = maternal_age_birth, parity_birth_num = parity_birth_num, 
        has_previous_birth = factor(has_previous_birth, levels = c("No", "Yes")), preceding_interval_months = preceding_interval_months, 
        child_sex = factor(child_sex, levels = c("Male", "Female")), multiple_birth = factor(multiple_birth, 
            levels = c("No", "Yes")), birthweight_kg = birthweight_kg, pregnancy_duration_weeks = pregnancy_duration_weeks, 
        csection = factor(csection, levels = c("No", "Yes")), skilled_attendance = factor(skilled_attendance, 
            levels = c("No", "Yes")), facility_delivery = factor(facility_delivery, levels = c("No", 
            "Yes")), skin_to_skin = factor(skin_to_skin, levels = c("No", "Yes")), breastfeeding_counselling = factor(breastfeeding_counselling, 
            levels = c("No", "Yes")), breastfeeding_observed = factor(breastfeeding_observed, levels = c("No", 
            "Yes")), education_interview = factor(character_raw(data, v_edu)), wealth_interview = factor(character_raw(data, 
            v_wealth)), residence_interview = factor(character_raw(data, v_residence)), bmi_interview = bmi_interview, 
        birthweight_source = factor(character_raw(data, v_m19a)))
    dplyr::mutate(out, birth_model_universe = is.finite(months_since_birth) & months_since_birth >= 0 & 
        months_since_birth < CFG$universe$birth_window_months & (!CFG$universe$birth_model_most_recent_only | 
        birth_index == 1), postnatal_universe = is.finite(months_since_birth) & months_since_birth >= 
        0 & months_since_birth < CFG$universe$postnatal_window_months & (!CFG$universe$postnatal_most_recent_only | 
        birth_index == 1), outcome_classifiable = !is.na(neonatal_death), primary_analytic_eligible = birth_model_universe & 
        outcome_classifiable & is.finite(weight) & weight > 0 & is.finite(psu) & is.finite(strata), postnatal_analytic_eligible = postnatal_universe & 
        outcome_classifiable & is.finite(weight) & weight > 0 & is.finite(psu) & is.finite(strata))
}

resolve_first_variable <- function(data, candidates, required = FALSE, concept = "") {
    hit <- candidates[candidates %in% names(data)]
    if (length(hit) == 0L) {
        if (required) 
            stop("Required variable for '", concept, "' not found. Candidates: ", paste(candidates, collapse = ", "))
        return(NA_character_)
    }
    hit[1]
}

get_variable_label <- function(x) attr(x, "label") %||% ""

numeric_raw <- function(data, var) {
    if (is.na(var) || !var %in% names(data)) 
        return(rep(NA_real_, nrow(data)))
    suppressWarnings(as.numeric(data[[var]]))
}

decode_birthweight_kg <- function(x) {
    x <- suppressWarnings(as.numeric(x))
    x[!is.na(x) & x >= 9000] <- NA_real_
    med <- stats::median(x, na.rm = TRUE)
    out <- if (is.finite(med) && med > 20) 
        x/1000
    else x
    out[!is.na(out) & (out < 0.4 | out > 7)] <- NA_real_
    out
}

decode_pregnancy_duration_weeks <- function(x) {
    x <- suppressWarnings(as.numeric(x))
    out <- rep(NA_real_, length(x))
    idx_days_code <- !is.na(x) & x >= 100 & x < 200
    idx_month_code <- !is.na(x) & x >= 200 & x < 300
    out[idx_days_code] <- x[idx_days_code] - 100
    out[idx_month_code] <- (x[idx_month_code] - 200) * 30.4375/7
    idx_weeks <- is.na(out) & !is.na(x) & x >= 20 & x <= 50
    out[idx_weeks] <- x[idx_weeks]
    idx_months <- is.na(out) & !is.na(x) & x >= 5 & x <= 12
    out[idx_months] <- x[idx_months] * 30.4375/7
    out[!is.na(out) & (out < 20 | out > 50)] <- NA_real_
    out
}

clean_yes_no <- function(x) dplyr::case_when(x == 1 ~ "Yes", x == 0 ~ "No", TRUE ~ NA_character_)

derive_delivery_facility <- function(x) {
    x <- suppressWarnings(as.numeric(x))
    dplyr::case_when(x >= 10 & x < 20 ~ "No", x >= 20 & x < 60 ~ "Yes", TRUE ~ NA_character_)
}

derive_skilled_attendance <- function(a, b, c) {
    m <- cbind(a, b, c)
    apply(m, 1, function(z) {
        if (all(is.na(z))) 
            return(NA_character_)
        if (any(z == 1, na.rm = TRUE)) 
            return("Yes")
        "No"
    })
}

character_raw <- function(data, var) {
    if (is.na(var) || !var %in% names(data)) 
        return(rep(NA_character_, nrow(data)))
    safe_factor_label(data[[var]])
}

derive_neonatal_outcome_days <- function(alive, b6, b7, followup_days) {
    age_death_days <- ifelse(b6 >= 100 & b6 < 200, b6 - 100, NA_real_)
    dplyr::case_when(alive == 0 & is.finite(age_death_days) & age_death_days >= 0 & age_death_days <= 
        27 ~ 1L, alive == 0 & is.finite(age_death_days) & age_death_days >= 28 ~ 0L, alive == 0 & is.finite(b7) & 
        b7 >= 1 ~ 0L, alive == 1 & is.finite(followup_days) & followup_days >= 28 ~ 0L, TRUE ~ NA_integer_)
}

derive_neonatal_outcome_month0 <- function(alive, b7, followup_days) {
    dplyr::case_when(alive == 0 & b7 == 0 ~ 1L, alive == 0 & is.finite(b7) & b7 >= 1 ~ 0L, alive == 1 & 
        is.finite(followup_days) & followup_days >= 28 ~ 0L, TRUE ~ NA_integer_)
}

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L || all(is.na(x))) y else x

safe_factor_label <- function(x) {
    if (inherits(x, "haven_labelled") || inherits(x, "haven_labelled_spss")) {
        return(as.character(haven::as_factor(x, levels = "labels")))
    }
    if (is.factor(x)) 
        return(as.character(x))
    as.character(x)
}
