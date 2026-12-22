# Standard populations for direct age adjustment.
#
# Sources, all accessed 2026-12-22, and their terms of use:
#
# [SEER] National Cancer Institute, SEER Program, Standard Populations:
#   https://seer.cancer.gov/stdpopulations/
#   https://seer.cancer.gov/stdpopulations/stdpop.19ages.html (table)
#   https://seer.cancer.gov/stdpopulations/stdpop.19ages.txt and
#   https://seer.cancer.gov/stdpopulations/stdpop.18ages.txt (data files;
#   standards 201 and 200, 203 and 204, 013, 010 and 009, 006)
#   NCI text may be reused with credit to the NCI as the source
#   (https://www.cancer.gov/policies/copyright-reuse).
# [NCHS] https://www.cdc.gov/nchs/hus/sources-definitions/age-adjustment.htm
#   (table I; ages 0, 1-4, 5-14, ..., 75-84, 85+). United States government.
# [STATCAN] Statistics Canada, Canadian Cancer Registry, Canada, July 1, 2011
#   population by age group:
#   https://www.statcan.gc.ca/en/statistical-programs/document/3207_D12_T9_V2
#   Statistics Canada Open Licence, source to be acknowledged
#   (https://www.statcan.gc.ca/en/reference/licence).
# [WHO] Ahmad OB et al. (2001), Age standardization of rates: a new WHO
#   standard, GPE Discussion Paper 31, tables 1 and 4:
#   https://cdn.who.int/media/docs/default-source/gho-documents/global-health-estimates/gpe_discussion_paper_series_paper31_2001_age_standardization_rates.pdf
#   The paper states no terms of use; only its percentages serve, as a check
#   of the SEER integers (https://seer.cancer.gov/stdpopulations/world.who.html).
# [EUROSTAT] Eurostat (2013), Revision of the European Standard Population,
#   KS-RA-13-028, annex F:
#   https://ec.europa.eu/eurostat/documents/3859598/5926869/KS-RA-13-028-EN.PDF
#   Reproduction is authorised provided the source is acknowledged.

five <- function(lo) sprintf("%02d-%02d", lo, lo + 4)
lab18 <- c(five(seq(0, 80, 5)), "85+")
lab19 <- c("00", "01-04", lab18[-1])
# The 18 group version adds the ages 0 and 1 to 4 of the 19 groups.
to18 <- function(pop) c(pop[1] + pop[2], pop[-(1:2)])

# Projected 2000 United States population, Census P25-1130 [SEER, NCHS].
us2000 <- c(3794901, 15191619, 19919840, 20056779, 19819518, 18257225,
            17722067, 19511370, 22179956, 22479229, 19805793, 17224359,
            13307234, 10654272, 9409940, 8725574, 7414559, 4900234, 4259173)
# The same standard rounded to a total of one million [SEER].
us_million <- c(13818, 55317, 72533, 73032, 72169, 66478, 64529, 71044,
                80762, 81851, 72118, 62716, 48454, 38793, 34264, 31773,
                26999, 17842, 15508)
# Segi world standard [SEER, WHO].
segi <- c(12000, 10000, 9000, 9000, 8000, 8000, 6000, 6000, 6000, 6000,
          5000, 4000, 4000, 3000, 2000, 1000, 500, 500)
# European standard of 2013 [EUROSTAT], up to 90 years and over.
esp <- c(5000, 5500, 5500, 5500, 6000, 6000, 6500, 7000, 7000, 7000, 7000,
         6500, 6000, 5500, 5000, 4000, 2500, 1500, 1000)
esp_lab <- c(five(seq(0, 85, 5)), "90+")
# The same standard with ages 0 (1000) and 1 to 4 (4000) apart and 85+
# together [EUROSTAT, SEER].
esp19 <- c(1000, 4000, esp[2:17], esp[18] + esp[19])
# Canadian population of July 1, 2011 [SEER; STATCAN for the 18 groups].
canada <- c(376321, 1522743, 1810433, 1918164, 2238952, 2354354, 2369841,
            2327955, 2273087, 2385918, 2719909, 2691260, 2353090, 2050443,
            1532940, 1153822, 919338, 701140, 643070)
# World population 2000 to 2025, rescaled to one million [SEER]. The WHO
# percentages add to 100.035 and do not separate age 0 from ages 1 to 4;
# SEER derives that split by interpolation.
who <- c(17917, 70652, 86870, 85970, 84670, 82171, 79272, 76073, 71475,
         65877, 60379, 53681, 45484, 37187, 29590, 22092, 15195, 9097, 6348)

# Published totals.
stopifnot(
  sum(us2000) == 274633642, sum(us_million) == 1e6, sum(segi) == 1e5,
  sum(esp) == 1e5, sum(esp19) == 1e5, sum(canada) == 34342780,
  sum(who) == 1e6
)
# Second sources: the ten year groups of [NCHS], the million as the rounded
# share of the population, ages 0 to 4 and 85+ of [STATCAN], and the
# percentages of [WHO], which differ by the rescaling and rounding only.
who_pct <- c(8.86, 8.69, 8.60, 8.47, 8.22, 7.93, 7.61, 7.15, 6.59, 6.04,
             5.37, 4.55, 3.72, 2.96, 2.21, 1.52, 0.91,
             0.44 + 0.15 + 0.04 + 0.005)
stopifnot(
  colSums(matrix(us2000[3:18], 2)) ==
    c(39976619, 38076743, 37233437, 44659185, 37030152, 23961506, 18135514,
      12314793),
  abs(us_million - 1e6 * us2000 / sum(us2000)) < 2,
  to18(canada)[1] == 1899064, canada[19] == 426739 + 216331,
  abs(to18(who) - 1e6 * who_pct / sum(who_pct)) < 1.1
)

mk <- function(std, lab, pop) {
  data.frame(standard = std, age_group = lab, population = pop)
}
both <- function(std, pop) {
  rbind(mk(std, lab19, pop), mk(paste0(std, "_18"), lab18, to18(pop)))
}
std_populations <- rbind(
  mk("us2000", lab19, us2000),
  mk("segi1960", lab18, segi),
  mk("esp2013", esp_lab, esp),
  mk("us2000_18", lab18, to18(us2000)),
  both("us2000_million", us_million),
  both("canada2011", canada),
  both("who2000_2025", who),
  mk("esp2013_19", lab19, esp19),
  mk("esp2013_18", lab18, to18(esp19))
)
usethis::use_data(std_populations, overwrite = TRUE)
