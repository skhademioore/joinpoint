#' Age adjusted death rates for six causes, United States 1900 to 1998
#'
#' Age adjusted death rates per 100,000 for accidents, cancer, heart
#' disease, influenza and pneumonia, stroke and tuberculosis in the Death
#' Registration States (1900 to 1932) and the United States (1933 to 1998),
#' with the resident population.
#'
#' @format A data frame with 594 rows and 4 columns:
#' \describe{
#'   \item{year}{Calendar year.}
#'   \item{cause}{Cause of death (factor).}
#'   \item{rate}{Age adjusted death rate per 100,000.}
#'   \item{population}{United States resident population.}
#' }
#' @source CDC National Center for Health Statistics, National Vital
#'   Statistics System, Age Adjusted Death Rates for Selected Causes, Death
#'   Registration States 1900 to 1932 and United States 1933 to 1998
#'   (HIST293), as compiled by van Doren T (2024), Estimating time points of
#'   significant change in cause-specific mortality: joinpoint regression in
#'   R, The Denominator, \doi{10.6069/JK1Y-7Z16}.
#' @examples
#' head(us_mortality)
#' table(us_mortality$cause)
"us_mortality"

#' Standard populations for age adjustment
#'
#' Standard population distributions by age group for direct age
#' adjustment with [age_adjust()] and [jp_cluster()], which accept the name
#' of a standard, for example `standard = "canada2011"`. They include the
#' standards offered by the NCI Joinpoint software.
#'
#' Standards in 19 age groups separate infants (0, 1-4, 5-9, ..., 85+).
#' Those whose name ends in `_18` are the same standards in 18 groups (0-4,
#' 5-9, ..., 85+). Choose the version whose groups are those of the data.
#'
#' | Standard | 19 groups | 18 groups | Total |
#' |---|---|---|---|
#' | United States 2000, population | `"us2000"` | `"us2000_18"` | 274,633,642 |
#' | United States 2000, standard million | `"us2000_million"` | `"us2000_million_18"` | 1,000,000 |
#' | Canada 2011 | `"canada2011"` | `"canada2011_18"` | 34,342,780 |
#' | World, WHO 2000 to 2025 | `"who2000_2025"` | `"who2000_2025_18"` | 1,000,000 |
#' | Europe (EU-27 plus EFTA 2011 to 2030) | `"esp2013_19"` | `"esp2013_18"` | 100,000 |
#' | World, Segi 1960 | | `"segi1960"` | 100,000 |
#'
#' `"esp2013"` is the European standard in the groups 0-4, 5-9, ..., 85-89,
#' 90+. Only the proportions of a standard matter for age adjusted rates.
#' The two forms of the 2000 United States standard differ by rounding.
#' The WHO percentages add to 100.035 and give one value for ages 0 to 4;
#' the integers, and the split of ages 0 and 1 to 4, are those of the SEER
#' Program.
#'
#' @format A data frame with 222 rows and 3 columns:
#' \describe{
#'   \item{standard}{Name of the standard.}
#'   \item{age_group}{Age group, such as `"00"`, `"01-04"` and `"85+"`.}
#'   \item{population}{Standard population of the age group.}
#' }
#' @source National Cancer Institute, SEER Program, Standard Populations,
#'   <https://seer.cancer.gov/stdpopulations/>, whose 2000 United States
#'   standard comes from United States Census Bureau, Current Population
#'   Reports P25-1130. Statistics Canada, Canadian Cancer Registry,
#'   population of July 1, 2011,
#'   <https://www.statcan.gc.ca/en/statistical-programs/document/3207_D12_T9_V2>
#'   (Statistics Canada Open Licence). Ahmad OB, Boschi-Pinto C, Lopez AD,
#'   Murray CJL, Lozano R, Inoue M (2001), Age standardization of rates: a
#'   new WHO standard, GPE Discussion Paper 31, World Health Organization.
#'   Eurostat (2013), Revision of the European Standard Population,
#'   \doi{10.2785/11470}. Segi M (1960), Cancer mortality for selected sites
#'   in 24 countries.
#' @examples
#' tapply(std_populations$population, std_populations$standard, sum)
#' subset(std_populations, standard == "canada2011_18")
"std_populations"

#' Prepregnancy body mass index in Ontario, 2012 to 2021
#'
#' Prepregnancy body mass index (BMI) of 1,170,997 singleton births in
#' Ontario, Canada, by fiscal year (April to March) from 2012-2013 to
#' 2021-2022: the number of births in each World Health Organization BMI
#' category, and the yearly mean and standard deviation of BMI.
#'
#' @format A data frame with 60 rows and 6 columns:
#' \describe{
#'   \item{year}{Start of the fiscal year (2012 is April 2012 to March
#'     2013).}
#'   \item{category}{BMI category (ordered from underweight to obesity
#'     class III).}
#'   \item{count}{Births in the category.}
#'   \item{births}{All births in the fiscal year.}
#'   \item{mean_bmi,sd_bmi}{Yearly mean and standard deviation of BMI in
#'     kg/m^2, rounded to one decimal and repeated over categories.}
#' }
#' @source Khademioore S, Darling EK, D'Souza R, Muraca GM, Guo Y,
#'   Anderson LN (2026). Prepregnancy body mass index in Ontario from 2012
#'   to 2022: a population-based descriptive study. Canadian Journal of
#'   Public Health. \doi{10.17269/s41997-026-01214-w}. Table 3, licensed
#'   under CC BY 4.0.
#' @examples
#' head(ontario_bmi)
"ontario_bmi"

#' Simulated life tables by year of diagnosis
#'
#' **Simulated data**, not from any registry: relative survival of cancer
#' patients in two stages, by year of diagnosis from 1990 to 2017 and followed
#' to the end of 2018, for up to five intervals of one year.
#'
#' The deaths were drawn from the model of [jp_survival()]. The excess hazard
#' falls by 2.0% a year in the stage `Local` (a slope of -0.02 without a
#' joinpoint). In the stage `Distant` the slope is -0.005 until 2004 and
#' -0.06 afterwards (-0.5% and -5.8% a year). The hazard of each year of
#' diagnosis also varies around the trend, with a standard deviation of 0.03
#' on the log scale.
#'
#' @format A data frame with 260 rows and 7 columns:
#' \describe{
#'   \item{stage}{`Local` or `Distant`.}
#'   \item{year}{Year of diagnosis.}
#'   \item{interval}{Interval since diagnosis, in years.}
#'   \item{at_risk}{Patients alive at the start of the interval.}
#'   \item{deaths}{Deaths from any cause in the interval.}
#'   \item{losses}{Patients whose follow-up ended in the interval.}
#'   \item{expected}{Expected probability of surviving the interval.}
#' }
#' @source Simulated; the script is `data-raw/simulated_survival.R` in the
#'   source repository.
#' @examples
#' head(simulated_survival)
"simulated_survival"
