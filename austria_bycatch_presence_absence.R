## =============================================================================
## Austria BG-trap bycatch: order composition (presence/absence)
##
## MAIN QUESTION
##   Does the set of orders each trap detects differ by trap type, season and year?
##
##   Translated into model terms (section 7 onwards):
##     order x trap            -> do trap types detect a different set of orders?
##     order x (month, month2) -> does the set of orders change through the season?
##     order x year            -> does the set of orders change across years?
##   Main effects of trap, month and year describe overall detection (i.e. richness),
##   which is not the question here.
##
## Input : austria_insect_taxdiv.xlsx, sheet "bycatch_longtable"
## Unit  : one record = region x trap x year x month. Each record pools several
##         traps and 2-3 trap-nights per trap (number not yet provided).
## =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(glmmTMB)
library(emmeans)
library(DHARMa)

## ---- 1. Read ----------------------------------------------------------------
raw <- read_excel("austria_insect_taxdiv.xlsx", sheet = "bycatch_longtable")
names(raw) <- c("order", "region", "trap", "year",
                "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct")

long <- raw |>
  pivot_longer(Apr:Oct, names_to = "month", values_to = "n")

## ---- 2. Zero rule (confirmed by the data collectors, Dec 2026) --------------
## Empty cell = 0 individuals of that order.
## Exception: empty Diptera = no sample (not run or lost), so the record is dropped.
## Data check: of 469 template cells with Diptera empty, 468 are empty for every
## order. The only exception is Vienna CO2 Aug 2019 (2 Araneae, nothing else),
## dropped as a probable lost Diptera sample; to be confirmed with the collectors.
dip <- long |>
  filter(order == "Diptera") |>
  select(region, trap, year, month, n_dip = n)

## Records with other orders recorded but Diptera empty (lost Diptera only?)
long |>
  left_join(dip, by = c("region", "trap", "year", "month")) |>
  filter(is.na(n_dip), !is.na(n)) |>
  distinct(region, trap, year, month)
## 1 record: Vienna, BG Sentinel + CO2, 2019, Aug -> dropped; ask the collectors

long <- long |>
  left_join(dip, by = c("region", "trap", "year", "month")) |>
  filter(!is.na(n_dip)) |>
  mutate(n = replace_na(n, 0))

nrow(distinct(long, region, trap, year, month))
## 182 records

## ---- 3. Exploration before subsetting ---------------------------------------
## 3a. Records per region x trap type
long |>
  distinct(region, trap, year, month) |>
  count(region, trap) |>
  as.data.frame()
##   Burgenland    CO2          60 | Lower Austria CO2   12 | Lower Austria Yeast 15
##   Salzburg      CO2           4 | Styria        CO2    4 | Tyrol BG Pro + Yeast 3
##   Upper Austria CO2           3 | Upper Austria Lure  20
##   Vienna        CO2          16 | Vienna        Lure  39 | Vienna Yeast         6

## 3b. Orders listed in the data template per region x trap type
long |>
  distinct(region, trap, order) |>
  count(region, trap, name = "orders_listed") |>
  as.data.frame()
## 26 orders everywhere except Salzburg (2: Araneae, Diptera) and Styria
## (3: Araneae, Coleoptera, Diptera)

## 3c. Records per trap type x year
long |>
  distinct(region, trap, year, month) |>
  count(trap, year) |>
  pivot_wider(names_from = year, values_from = n, values_fill = 0, names_sort = TRUE) |>
  as.data.frame()
## BG Pro + Yeast: 2025 only (3 records)
## CO2: 2014-2024; Lure: 2017-2025; Yeast: 2021-2025

## 3d. Records per region x year (relevant for section 12)
long |>
  distinct(region, trap, year, month) |>
  count(region, year) |>
  pivot_wider(names_from = year, values_from = n, values_fill = 0, names_sort = TRUE) |>
  as.data.frame()
## 2014-2015: Burgenland, Lower Austria, Upper Austria, Vienna (all CO2)
## 2016: Burgenland only; 2017-2018: Burgenland and Vienna
## 2019: Burgenland, Vienna, Salzburg, Styria
## 2020-2025: Burgenland (to 2024), Vienna, Upper Austria (Lure, 2020-2023),
##            Lower Austria (Yeast, from 2021), Tyrol (2025)

## ---- 4. Subsetting -------------------------------------------------------------
## Rationale:
##  - Salzburg and Styria: only 2-3 orders were listed (3b). For the other orders we
##    cannot tell absence from "not recorded", so presence/absence is undefined.
##  - BG Pro + Yeast: Tyrol 2025 only, 3 records (3a, 3c). A trap type with 3 records
##    cannot support trap x order contrasts, and it adds no year information.
long <- long |>
  filter(!region %in% c("Salzburg", "Styria"),
         trap != "BG Pro + Yeast")

nrow(distinct(long, region, trap, year, month))
## 171 records

## ---- 5. Prevalence and choice of modelled orders ------------------------------
prev <- long |>
  group_by(order) |>
  summarise(prevalence = mean(n > 0), detections = sum(n > 0)) |>
  arrange(prevalence)
print(as.data.frame(prev))
## >= 90%: Diptera 100%, Hymenoptera 94%, Hemiptera 92%
## 10-90%: Coleoptera 85, Araneae 81, Lepidoptera 75, Collembola 60, Psocoptera 58,
##         Dermaptera 33, Parasitiformes 16, Pseudoscorpiones 15, Blattodea 11, Neuroptera 11
## <= 10% (1-12 detections each): 13 orders

## Detections per order x trap, to check for empty cells (complete separation)
det_trap <- long |>
  group_by(order, trap) |>
  summarise(detections = sum(n > 0), records = n(), .groups = "drop") |>
  pivot_wider(names_from = trap, values_from = c(detections, records))
print(as.data.frame(det_trap))
## Neuroptera: 17 detections with CO2, 0 with CO2 + Lure, 1 with Yeast
## Blattodea: 2 CO2, 16 CO2 + Lure, 1 Yeast
## Pseudoscorpiones: 1 with Yeast

## Rationale for the modelled orders:
##  - Orders present in >= 90% of records carry almost no presence/absence
##    information: their detection probability is ~1 everywhere. Diptera (100%)
##    cannot be modelled at all and is used as the catch-size covariate instead.
##  - Orders present in <= 10% of records (1-12 detections) give unstable estimates
##    for 2 x (trap + season + year) interaction terms. Reported descriptively.
##  - Neuroptera has 0 detections with CO2 + Lure: complete separation, its Lure
##    coefficient would be infinite. Excluded from the model and reported
##    descriptively (17 of 18 detections with CO2 alone is itself a result).
orders_mod <- c("Araneae", "Blattodea", "Coleoptera", "Collembola", "Dermaptera",
                "Lepidoptera", "Parasitiformes", "Pseudoscorpiones", "Psocoptera")

## ---- 6. Descriptive heatmaps (all 26 orders) -----------------------------------
heat_trap <- long |>
  group_by(order, trap) |>
  summarise(freq = mean(n > 0), .groups = "drop")

p_heat_trap <- ggplot(heat_trap, aes(trap, reorder(order, freq), fill = freq)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = round(100 * freq)), size = 3, col = "orange") +
  scale_fill_viridis_c(name = "% records\nwith order",
                       option = "mako",
                       labels = scales::percent) +
  labs(x = NULL, y = NULL) +
  theme_minimal()
p_heat_trap
ggsave("pa_heatmap_trap.png", p_heat_trap, width = 7, height = 7, dpi = 200)

heat_month <- long |>
  mutate(month = factor(month, levels = c("Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct"))) |>
  group_by(order, month) |>
  summarise(freq = mean(n > 0), .groups = "drop")

p_heat_month <- ggplot(heat_month, aes(month, reorder(order, freq), fill = freq)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = round(100 * freq)), size = 3, col = "orange") +
  scale_fill_viridis_c(name = "% records\nwith order",
                       option = "mako",
                       labels = scales::percent) +
  labs(x = NULL, y = NULL) +
  theme_minimal()
p_heat_month
ggsave("pa_heatmap_month.png", p_heat_month, width = 7, height = 7, dpi = 200)

## Seasonal detection by trap type (raw frequencies, no model)
heat_month_trap <- long |>
  mutate(month = factor(month, levels = c("Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct"))) |>
  group_by(order, trap, month) |>
  summarise(freq = mean(n > 0), records = n_distinct(paste(region, year)), .groups = "drop")

heat_month_trap |>
  distinct(trap, month, records) |>
  pivot_wider(names_from = month, values_from = records, values_fill = 0) |>
  as.data.frame()
## records per trap x month (the denominator of each cell):
##   CO2:   Apr 4, May 16, Jun 17, Jul 16, Aug 13, Sep 14, Oct 11
##   Lure:  May-Aug 12 each, Sep 11, no Apr or Oct
##   Yeast: May 1, Jun 1, Jul 5, Aug 6, Sep 5, Oct 3
## -> Yeast cells in May-June rest on a single record each: do not read them

p_heat_month_trap <- ggplot(heat_month_trap, aes(month, reorder(order, freq), fill = freq)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = round(100 * freq)), size = 2.5, col = "orange") +
  facet_wrap(~ trap, nrow = 1) +
  scale_fill_viridis_c(name = "% records\nwith order",
                       option = "mako",
                       labels = scales::percent) +
  labs(x = NULL, y = NULL) +
  theme_minimal()
p_heat_month_trap
ggsave("pa_heatmap_month_trap.png", p_heat_month_trap, width = 13, height = 7, dpi = 200)

heat_year <- long |>
  group_by(order, trap, year) |>
  summarise(freq = mean(n > 0), .groups = "drop")

p_heat_year <- ggplot(heat_year, aes(factor(year), reorder(order, freq), fill = freq)) +
  geom_tile(colour = "white") +
  facet_wrap(~ trap, ncol = 1, scales = "free_x") +
  scale_fill_viridis_c(name = "% records\nwith order",
                       option = "mako",
                       labels = scales::percent) +
  labs(x = NULL, y = NULL) +
  theme_minimal()
p_heat_year
ggsave("pa_heatmap_year.png", p_heat_year, width = 9, height = 12, dpi = 200)

## Diptera: always present, so shown as catch per record instead of detection.
## This is the catch-size covariate (log_dip) used in the models.
p_dip_month <- long |>
  filter(order == "Diptera") |>
  mutate(month = factor(month, levels = c("Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct"))) |>
  ggplot(aes(month, n_dip, fill = trap)) +
  geom_boxplot(outlier.size = 1) +
  scale_y_log10() +
  labs(x = NULL, y = "Diptera per record (log scale)", fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")
p_dip_month
ggsave("pa_diptera_month.png", p_dip_month, width = 8, height = 5, dpi = 200)

## ---- 7. Model data -----------------------------------------------------------
## One row per record x modelled order.
##
## Why year and month are expressed relative to July 2022:
##  With interactions in the model, the trap coefficients (and the emmeans trap
##  contrasts) are evaluated where year_c = 0 and month_c = 0. That point should lie
##  inside the data of every trap type, otherwise the trap comparison is an
##  extrapolation. 2022 is the only year near the middle of the series where all three
##  trap types have data (CO2 2014-2024, Lure 2017-2025, Yeast 2021-2025); July is the
##  middle of the May-September season. The centre of the year series alone (~2019)
##  would place the Yeast comparison two years before its first record.
##  Centring changes no slope, test, prediction or fit; only what the intercept and
##  main effects refer to.
##
## log_dip: log Diptera count per record. A catch-size (effort) proxy, used because the
## number of traps and trap-nights per record is not yet available. Diptera are not
## among the modelled orders, so the proxy is not part of the response.
pa <- long |>
  filter(order %in% orders_mod) |>
  mutate(present = as.integer(n > 0),
         order   = factor(order),
         trap    = factor(trap),
         region  = factor(region),
         sample  = factor(paste(region, trap, year, month, sep = "_")),
         month_n = match(month, c("Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct")) + 3,
         month_c = month_n - 7,
         year_c  = year - 2022,
         log_dip = log(n_dip))

nrow(pa)
## 1539 rows = 171 records x 9 orders
nlevels(pa$sample)
## 171

## ---- 8. Models ---------------------------------------------------------------
## Question: does the set of orders each trap detects differ by trap type, season
## and year? -> tested by the order x trap, order x season and order x year terms.
##
## Binomial, cloglog link: P(present) = 1 - exp(-rate x effort).
## Unmeasured effort per record multiplies the rate of every order equally,
## so on the cloglog scale it is a constant per record, absorbed by (1 | sample).
## The order x ... interactions are therefore not biased by effort differences
## between records, as long as effort scales all orders' detection rates the same way.
## (1 | region): regions differ in their overall detection level.

## 8a. Full model
m_full <- glmmTMB(present ~ order * (trap + year_c + month_c + I(month_c^2)) +
                    (1 | region) + (1 | sample),
                  family = binomial(link = "cloglog"), data = pa)
summary(m_full)
## Random effects: region SD 0.85, sample SD 0.84
## Main effects describe overall detection (= richness), not composition:
##   Lure +1.43 (SE 0.49) vs CO2; Yeast -0.40 (SE 0.58)
## Composition terms worth noting (cloglog scale):
##   Blattodea x Lure +2.33 (SE 0.87); Parasitiformes x Yeast +2.27 (SE 0.77);
##   Collembola x Yeast -1.32 (SE 0.68); Collembola x year +0.22 (SE 0.07);
##   Lepidoptera x year -0.14 (SE 0.07)

## 8b. Is the record-level random intercept needed?
m_nosample <- glmmTMB(present ~ order * (trap + year_c + month_c + I(month_c^2)) +
                        (1 | region),
                      family = binomial(link = "cloglog"), data = pa)
AIC(m_full, m_nosample)
anova(m_full, m_nosample)
## m_full 1390.5 (56 df), m_nosample 1479.1 (55 df): the record RE is needed (dAIC = 89)

## 8c. Does an explicit catch-size proxy add anything beyond (1 | sample)?
m_full_dip <- glmmTMB(present ~ order * (trap + year_c + month_c + I(month_c^2)) +
                        log_dip + (1 | region) + (1 | sample),
                      family = binomial(link = "cloglog"), data = pa)
AIC(m_full, m_full_dip)
anova(m_full, m_full_dip)
## m_full 1390.5, m_full_dip 1296.1: dAIC = 94 in favour of the proxy
## log_dip = 0.65 (cloglog scale); region SD 0.85 -> 0.44, sample SD 0.84 -> 0.47
## Lure main effect 1.43 -> 0.81: part of the Lure's higher detection is catch size
## -> m_full_dip is the main model from here on

## 8c-bis. Is the record random intercept still needed once log_dip is in the model?
## (8b tested it without log_dip; the relevant comparison for the main model is this one)
## (1 | sample) adds ONE parameter (the between-record variance); the 171 record values
## are shrunk towards zero. It is identifiable because each record has 9 rows (one per order).
m_dip_norec <- glmmTMB(present ~ order * (trap + year_c + month_c + I(month_c^2)) +
                         log_dip + (1 | region),
                       family = binomial(link = "cloglog"), data = pa)
AIC(m_dip_norec, m_full_dip)
anova(m_dip_norec, m_full_dip)
## m_dip_norec 1308.4 (56 df), m_full_dip 1296.1 (57 df): dAIC = 12 for one parameter
## LRT: Chisq = 14.3, 1 df, p = 0.00016 (conservative: a variance is tested at its
## boundary of zero, so the correct p is about half of this)
## (without log_dip the gain was 89: catch size explains most of what the record RE absorbs)
## record SD in m_full_dip = 0.47 -> clearly above zero, the record RE stays

## What the record RE does to the standard errors
cbind(SE_with_record = sqrt(diag(vcov(m_full_dip)$cond)),
      SE_without     = sqrt(diag(vcov(m_dip_norec)$cond)))
## record-level terms (trap, year, month, month^2, log_dip): SEs 14-26% larger with the RE
##   e.g. Lure 0.437 vs 0.360; year 0.051 vs 0.044; log_dip 0.069 vs 0.054
## composition terms (order x ...): 0-13% larger, e.g. Blattodea x Lure 0.875 vs 0.875
## -> without the RE, record-level effects would be tested as if 1539 rows were independent;
##    the answers to the main question (order x ...) do not depend on it

## 8d. How much do the composition terms explain?
## R2 (Nakagawa, latent scale) for the main model alone is hard to read, because most
## of it comes from order identity: Coleoptera is almost always present, Blattodea
## almost never. Compare nested models to isolate the part that answers the question.
m_order <- glmmTMB(present ~ order + (1 | region) + (1 | sample),
                   family = binomial(link = "cloglog"), data = pa)
m_main  <- glmmTMB(present ~ order + trap + year_c + month_c + I(month_c^2) + log_dip +
                     (1 | region) + (1 | sample),
                   family = binomial(link = "cloglog"), data = pa)
performance::r2(m_order)
## marginal 0.398, conditional 0.588 -> order identity alone
performance::r2(m_main)
## marginal 0.541, conditional 0.594 -> + overall detection (trap, season, year, catch)
performance::r2(m_full_dip)
## marginal 0.678, conditional 0.743 -> + composition terms (order x ...)
AIC(m_order, m_main, m_full_dip)
## 1492.3 / 1373.9 / 1296.1
## Reading: the composition interactions add 0.14 to the marginal R2 (0.54 -> 0.68).
## That 0.14 is the part of the R2 that answers the main question; the 0.68 total
## mostly reflects that orders differ in baseline prevalence.

## ---- 9. Tests of composition (likelihood-ratio tests, on m_full_dip) ---------
## Does the set of orders differ between trap types?  (order x trap)
m_no_trap <- glmmTMB(present ~ order * (year_c + month_c + I(month_c^2)) + trap +
                       log_dip + (1 | region) + (1 | sample),
                     family = binomial(link = "cloglog"), data = pa)
anova(m_no_trap, m_full_dip)
## Chisq = 53.2, 16 df, p = 6.9e-06 -> the set of orders differs between trap types
## (without log_dip: Chisq = 51.5, p = 1.3e-05)

## Does the set of orders change through the season?  (order x month, order x month^2)
m_no_season <- glmmTMB(present ~ order * (trap + year_c) + month_c + I(month_c^2) +
                         log_dip + (1 | region) + (1 | sample),
                       family = binomial(link = "cloglog"), data = pa)
anova(m_no_season, m_full_dip)
## Chisq = 77.1, 16 df, p = 5.6e-10 -> the set of orders changes through the season
## (without log_dip: Chisq = 73.2, p = 2.7e-09)

## Does the set of orders change across years?  (order x year)
m_no_year <- glmmTMB(present ~ order * (trap + month_c + I(month_c^2)) + year_c +
                       log_dip + (1 | region) + (1 | sample),
                     family = binomial(link = "cloglog"), data = pa)
anova(m_no_year, m_full_dip)
## Chisq = 37.4, 8 df, p = 9.8e-06 -> the set of orders changes across years
## (without log_dip: Chisq = 32.0, p = 9.5e-05). See section 13 before trusting this.

## Robustness of the composition terms to the catch-size proxy:
## interaction coefficients with and without log_dip
cbind(no_proxy = fixef(m_full)$cond,
      proxy    = fixef(m_full_dip)$cond[names(fixef(m_full)$cond)])
## order x ... interaction coefficients: r = 0.997, largest change 0.11.
## As expected under cloglog: per-record effort shifts all orders equally, so the
## composition terms barely depend on how effort is handled. Main effects do.

## ---- 10. Residual checks --------------------------------------------------------
res_dip <- simulateResiduals(m_full_dip)
plot(res_dip)
## QQ: KS p = 0.31, dispersion p = 0.10, outlier test p = 0.39; residuals vs predicted:
## no significant problems
testDispersion(res_dip)
## nonparametric dispersion test p = 0.15
plotResiduals(res_dip, form = pa$order)
## within-order uniformity and Levene test n.s.
plotResiduals(res_dip, form = pa$trap)
## within-trap uniformity and Levene test n.s.
## -> no evidence of misfit

## ---- 11. Marginal means per order (m_full_dip) ------------------------------
## All predictions refer to a "typical record":
##  - July 2022 (the reference point, see section 7);
##  - region and sample random effects set to 0 (an average region and record);
##  - log_dip fixed at the median across records, i.e. a record with a typical catch
##    size (about 207 Diptera). Diptera are used here only as a measure of how much the
##    trap caught overall; nothing is compared with the Diptera themselves.
med_log_dip <- median(pa$log_dip)
med_log_dip
## 5.33 -> exp(5.33) = 207 Diptera per record

emm_trap <- emmeans(m_full_dip, ~ trap | order,
                    at = list(year_c = 0, month_c = 0, log_dip = med_log_dip),
                    type = "response")
emm_trap
## Detection probability, CO2 / CO2 + Lure / Yeast (typical record):
##   Araneae          0.90 / 0.99 / 0.90
##   Blattodea        0.02 / 0.40 / 0.03
##   Coleoptera       0.95 / 0.99 / 1.00
##   Collembola       0.83 / 0.90 / 0.38
##   Dermaptera       0.32 / 0.66 / 0.44
##   Lepidoptera      0.95 / 0.99 / 1.00
##   Parasitiformes   0.05 / 0.20 / 0.33
##   Pseudoscorpiones 0.12 / 0.16 / 0.06
##   Psocoptera       0.35 / 0.82 / 0.69
## CIs are wide near 0 and 1

## Difference from CO2, in detection probability (percentage points)
ct_trap <- contrast(regrid(emm_trap), method = "trt.vs.ctrl", ref = 1)
summary(ct_trap, infer = TRUE)
## Differences from CO2 (percentage points, Dunnett-adjusted):
##   Lure:  Blattodea +38 (p = 0.005), Dermaptera +34 (p = 0.027), Psocoptera +47 (p = 0.0001),
##          Parasitiformes +15 (p = 0.061)
##   Yeast: Collembola -45 (p = 0.014), Parasitiformes +29 (p = 0.065), Psocoptera +34 (p = 0.089)
##   All other contrasts p > 0.5
## Yeast rests on 21 records: treat its contrasts as indicative

## Seasonal profile per order, CO2 trap, typical record in 2022
emm_month <- emmeans(m_full_dip, ~ month_c | order,
                     at = list(month_c = -2:3, year_c = 0, log_dip = med_log_dip,
                               trap = "BG Sentinel + CO2"),
                     type = "response")
emm_month
## Seasonal profiles (CO2, 2022), May -> Oct:
##   Lepidoptera      0.68 -> peak 0.95 (Jul) -> 0.05 (Oct): sharp autumn drop
##   Dermaptera       0.14 -> peak 0.32 (Jul) -> 0.03
##   Pseudoscorpiones 0.29 (May) -> 0.02 (Oct): spring taxon
##   Blattodea        rises from 0.003 (May) to 0.03 (Aug-Sep)
##   Araneae, Collembola, Coleoptera, Psocoptera, Parasitiformes: broadly flat

## Year trend per order (cloglog scale; exp(slope) = detection-rate ratio per year)
tr_year <- emtrends(m_full_dip, ~ order, var = "year_c")
summary(tr_year, infer = TRUE)
## Slopes per year (cloglog; exp(slope) = rate ratio per year), averaged over traps:
##   Lepidoptera -0.26 (95% CI -0.38 to -0.14, p < 0.0001) -> detection rate -23% per year
##   Collembola  +0.14 (0.04 to 0.23, p = 0.004)           -> +15% per year
##   Araneae     -0.10 (-0.20 to 0.004, p = 0.059)
##   All others p > 0.2

## ---- 12. Plots of the marginal means ------------------------------------------
emm_trap_df <- as.data.frame(emm_trap)

p_emm_trap <- ggplot(emm_trap_df, aes(prob, trap, colour = trap)) +
  geom_pointrange(aes(xmin = asymp.LCL, xmax = asymp.UCL)) +
  facet_wrap(~ order, ncol = 3) +
  scale_x_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = "Detection probability (July 2022, record with a typical catch size)", y = NULL) +
  theme_bw() + theme(legend.position = "none")
p_emm_trap
ggsave("pa_emm_trap.png", p_emm_trap, width = 9, height = 7, dpi = 200)

emm_month_df <- as.data.frame(emm_month)
emm_month_df$month <- factor(c("May", "Jun", "Jul", "Aug", "Sep", "Oct")[emm_month_df$month_c + 3],
                             levels = c("May", "Jun", "Jul", "Aug", "Sep", "Oct"))

p_emm_month <- ggplot(emm_month_df, aes(month, prob, group = 1)) +
  geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL), alpha = .2) +
  geom_line() +
  facet_wrap(~ order, ncol = 3) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = NULL, y = "Detection probability (CO2 trap, 2022, typical catch size)") +
  theme_bw()
p_emm_month
ggsave("pa_emm_month.png", p_emm_month, width = 9, height = 7, dpi = 200)
## Diptera are not in this figure because they are present in every record
## (detection probability = 1). Their seasonal pattern is shown as catch per record
## in p_dip_month (section 6).

## ---- 13. Sensitivity: are the year trends real, or regional differences? ------
## Problem:
##  The order x year test (section 9) could be misleading. Which regions contribute
##  records changes over time (3d): 2014-2015 have four regions, 2016 only Burgenland,
##  2017-2018 Burgenland and Vienna. The model lets composition differ by trap type, but not by
##  region. If, say, Lepidoptera are detected more often in Lower Austria, and Lower
##  Austria only contributes in 2014-2015, the model would show this as a Lepidoptera
##  decline over time.
##
## Two checks. If the year trends were regional differences in disguise, they would
## shrink or vanish in both.

## 13a. Check 1: allow each region its own composition
## (1 | region:order) lets every order have its own detection level in each region.
## Regional composition differences are then absorbed by this term and can no longer
## show up as order x year.
m_ro <- glmmTMB(present ~ order * (trap + year_c + month_c + I(month_c^2)) + log_dip +
                  (1 | region) + (1 | region:order) + (1 | sample),
                family = binomial(link = "cloglog"), data = pa)
AIC(m_full_dip, m_ro)
## 1296.1 vs 1297.4; region:order SD = 0.18 -> composition barely differs by region
summary(emtrends(m_ro, ~ order, var = "year_c"), infer = TRUE)
## Lepidoptera -0.26 (p < 0.0001), Collembola +0.14 (p = 0.004): unchanged

m_ro_noyear <- glmmTMB(present ~ order * (trap + month_c + I(month_c^2)) + year_c + log_dip +
                         (1 | region) + (1 | region:order) + (1 | sample),
                       family = binomial(link = "cloglog"), data = pa)
anova(m_ro_noyear, m_ro)
## order x year: Chisq = 35.0, 8 df, p = 2.7e-05 (vs 37.4 without region:order)

## The same logic applies to trap types, which are also tied to regions
## (Lure only in Vienna and Upper Austria):
m_ro_notrap <- glmmTMB(present ~ order * (year_c + month_c + I(month_c^2)) + trap + log_dip +
                         (1 | region) + (1 | region:order) + (1 | sample),
                       family = binomial(link = "cloglog"), data = pa)
anova(m_ro_notrap, m_ro)
## order x trap: Chisq = 36.8, 16 df, p = 0.002 (vs 53.2 without region:order)
## -> part of the trap differences could be regional, but most remain

## 13b. Check 2: one region, one trap type, same sites
## Burgenland, BG Sentinel + CO2, 2014-2024, 60 records: here the year cannot be
## confounded with region or trap type.
bg <- pa |>
  filter(region == "Burgenland") |>
  droplevels()

m_bg <- glmmTMB(present ~ order * (year_c + month_c + I(month_c^2)) + log_dip + (1 | sample),
                family = binomial(link = "cloglog"), data = bg)
summary(emtrends(m_bg, ~ order, var = "year_c"), infer = TRUE)
## Lepidoptera -0.28 (95% CI -0.51 to -0.04, p = 0.021)
## Collembola  +0.37 (0.16 to 0.58, p = 0.0004)
## All others p > 0.18
## -> same two trends, same direction, similar size

m_bg_noyear <- glmmTMB(present ~ order * (month_c + I(month_c^2)) + year_c + log_dip + (1 | sample),
                       family = binomial(link = "cloglog"), data = bg)
anova(m_bg_noyear, m_bg)
## order x year in Burgenland alone: Chisq = 32.1, 8 df, p = 9.1e-05

## 13c. Conclusion of the checks: the trends are not regional artefacts.
## A remaining explanation is a change in how samples were sorted. Raw frequencies:
bg |>
  filter(order %in% c("Lepidoptera", "Collembola")) |>
  group_by(order, year) |>
  summarise(freq = mean(present), records = n(), .groups = "drop") |>
  as.data.frame()
## Collembola:  2014 0.17, 2015 0.29, 2016 1.00, 2017 0.40, 2018 0.00, 2019-2024 0.67-1.00
##   -> a step change in a tiny, easily missed taxon at the same sites:
##      ask whether sorting or the sorter changed around 2016-2019 before interpreting
## Lepidoptera: 2014 1.00, 2015 0.86, 2016 0.80, 2017 0.60, 2018 1.00, 2019-2024 0.67-0.83
##   -> gradual decline, more plausible biologically, but modest in raw terms

## ---- 14. Does seasonality differ between trap types? -----------------------------
## Question: do trap types differ in WHEN they detect bycatch, and if so, does this
## differ between orders?
## In the main model, season interacts with order but not with trap: for each order,
## the seasonal curve has the same shape for every trap type, only shifted. Here we
## test whether the data support relaxing that.
##
## Subset: CO2 and CO2 + Lure, May-September. Yeast is excluded because it has one
## record each in May and June (see the records per trap x month in section 6), and
## Lure has no April or October records.
cl <- pa |>
  filter(trap != "BG Sentinel + Yeast", month_c >= -2, month_c <= 2) |>
  droplevels()
nlevels(cl$sample)
## 135 records

## 14a. Reference: main model structure on this subset
m_cl <- glmmTMB(present ~ order * (trap + year_c + month_c + I(month_c^2)) +
                  log_dip + (1 | region) + (1 | sample),
                family = binomial(link = "cloglog"), data = cl)

## 14b. Seasonality differs by trap, separately for each order (order x trap x season)
m_cl_3way <- glmmTMB(present ~ order * trap * (month_c + I(month_c^2)) + order * year_c +
                       log_dip + (1 | region) + (1 | sample),
                     family = binomial(link = "cloglog"), data = cl)
anova(m_cl, m_cl_3way)
## Chisq = 27.7, 18 df, p = 0.066; AIC 1023.6 vs 1031.9; singular convergence warning
## -> not supported: the data cannot estimate order-specific seasonality per trap

## 14c. Seasonality differs by trap, the same for all orders (trap x season)
m_cl_ts <- glmmTMB(present ~ order * (trap + year_c + month_c + I(month_c^2)) +
                     trap:(month_c + I(month_c^2)) +
                     log_dip + (1 | region) + (1 | sample),
                   family = binomial(link = "cloglog"), data = cl)
anova(m_cl, m_cl_ts)
## Chisq = 9.4, 2 df, p = 0.009; AIC 1023.6 vs 1018.3
## -> supported: CO2 and CO2 + Lure differ in WHEN they detect bycatch overall,
##    with no evidence that they differ in WHICH orders they detect at which time
summary(m_cl_ts)
## Lure x month +0.27 (SE 0.10, p = 0.005); Lure x month^2 +0.12 (SE 0.08, p = 0.15)
## -> relative to CO2, the Lure's detection rate increases through the season:
##    CO2 detection declines from July onwards, the Lure's holds up to September

## 14d. Seasonal detection probability by trap type (m_cl_ts), typical record in 2022
emm_month_trap <- emmeans(m_cl_ts, ~ month_c | order * trap,
                          at = list(month_c = -2:2, year_c = 0, log_dip = med_log_dip),
                          type = "response")
emm_month_trap

emm_month_trap_df <- as.data.frame(emm_month_trap)
emm_month_trap_df$month <- factor(c("May", "Jun", "Jul", "Aug", "Sep")[emm_month_trap_df$month_c + 3],
                                  levels = c("May", "Jun", "Jul", "Aug", "Sep"))

p_emm_month_trap <- ggplot(emm_month_trap_df,
                           aes(month, prob, colour = trap, fill = trap, group = trap)) +
  geom_ribbon(aes(ymin = asymp.LCL, ymax = asymp.UCL), alpha = .15, colour = NA) +
  geom_line() +
  facet_wrap(~ order, ncol = 3) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = NULL, y = "Detection probability (2022, typical catch size)",
       colour = NULL, fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")
p_emm_month_trap
ggsave("pa_emm_month_trap.png", p_emm_month_trap, width = 9, height = 8, dpi = 200)
## Caption for any report: curves differ between traps in overall level and timing;
## the difference in timing between traps is the same for all orders (by construction,
## as order-specific trap seasonality is not supported, 14b).

## =============================================================================
## 15. INFORMATION NEEDED FROM THE DATA COLLECTORS
## =============================================================================
## Ranked by how much each would change the results.
##
## 1. Effort per record: number of traps and number of trap-nights pooled in each
##    region x trap x year x month record (e.g. Vienna Zoo: 5 traps x 2 nights = 10).
##    -> replaces log_dip with offset(log(trap_nights)); firms up the trap comparisons
##       and all main effects. The composition terms are expected to change little.
##
## 2. Number of sites pooled per record.
##    -> pooling more sites adds habitats, which can raise detection of habitat-specific
##       orders more than others; this would bias the composition terms, unlike effort.
##
## 3. Sorting history: did the sorter, the sorting protocol or the magnification change
##    over the years, in particular around 2016-2019 in Burgenland?
##    -> decides whether the Collembola increase is reported or treated as an artefact.
##
## 4. Vienna, BG Sentinel + CO2, August 2019: Diptera empty but 2 Araneae recorded.
##    Lost Diptera sample, data-entry gap, or true zero?
##
## 5. Trap composition per record: were different trap types ever run at the same site
##    in the same weeks (e.g. Vienna 2021-2022, CO2 + Lure and Yeast)?
##    -> paired samples would separate trap effects from region and site effects.
##
## 6. Optional, larger effort: data per trap and collection date with site coordinates.
##    -> needed only if the group wants site-level variation or environmental drivers.
