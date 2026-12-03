#========================================================================================#
#' Section 0 (limitations): each country's sample years vs the years the (fixed-in-time)
#' heterogeneity variables describe.
#'
#'   sample_periods.pdf          one bar per country: years in the reg sample
#'                               (darker = more unit-years), with the variables' reference years shaded
#'   tables/tab_sample_periods.tex  share of unit-years before 2000, 2000-2010, after 2010
#'
#' Run on a login node (reads the panel, ~1 GB): Rscript 2_analysis/index/R/61_sample_periods.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
# The main regression sample (treatment and lagged controls at t, t-1; temperature)
uy <- load_panel(LAGS) |>
  distinct(iso, country_group, admin_code, year)

by_cy <- count(uy, iso, year, name = "units")
ord <- uy |> group_by(iso) |> summarise(start = min(year), n = n()) |> arrange(desc(start), n)
by_cy <- mutate(by_cy, iso = factor(iso, ord$iso))
p <- ggplot(by_cy, aes(year, iso, fill = units)) +
  annotate("rect", xmin = 1999.5, xmax = 2010.5, ymin = -Inf, ymax = Inf, fill = BLUE, alpha = 0.12) +
  annotate("text", x = 2005, y = Inf, vjust = -0.4, label = "variables measured\n(about 2000-2010)", size = 2.8, colour = BLUE) +
  geom_tile(height = 0.75) +
  scale_fill_gradientn(colours = VULN_RAMP[3:9], trans = "log10", name = "admin units\nin the sample") +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_deck(9) + theme(panel.grid.major.y = element_blank(), plot.margin = margin(34, 5, 5, 5),
                        axis.text.y = element_text(size = 6))
save_pdf(p, "sample_periods.pdf", w = 9, h = 6)

tab <- uy |>
  mutate(period = cut(year, c(-Inf, 1999, 2010, Inf), labels = c("before 2000", "2000-2010", "after 2010"))) |>
  count(period) |> mutate(share = scales::percent(n / sum(n), 1), n = scales::comma(n)) |>
  rename(Period = period, `Unit-years` = n, Share = share)
write_tex(tab, "tab_sample_periods.tex")
print(tab)
print(uy |> group_by(iso) |> summarise(first = min(year), last = max(year), units = n_distinct(admin_code)) |>
        arrange(first), n = Inf)
