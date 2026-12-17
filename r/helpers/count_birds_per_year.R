library(dplyr)

traits <- c("mass", "tarsus", "wing")
target_years <- 2011:2020

counts <- bind_rows(lapply(traits, function(trait) {

  prepared_file <- file.path(
    "results/cache",
    paste0("prepared_helgeland_", trait, "_all_v1.rds")
  )

  pheno <- readRDS(prepared_file)$pheno_data |>
    filter(!is.na(y), !is.na(year_num))

  # Original training period
  fixed_train_years <- 1998:2010

  fixed_train_birds <- pheno |>
    filter(year_num %in% fixed_train_years) |>
    pull(ringnr) |>
    unique()

  bind_rows(lapply(target_years, function(yr) {

    target_data <- pheno |>
      filter(year_num == yr)

    target_birds <- unique(target_data$ringnr)

    # New experiment: incorporate even years before target year
    updated_train_years <- c(
      1998:2010,
      c(2012, 2014, 2016, 2018)[
        c(2012, 2014, 2016, 2018) < yr
      ]
    )

    updated_train_birds <- pheno |>
      filter(year_num %in% updated_train_years) |>
      pull(ringnr) |>
      unique()

    tibble(
      trait = trait,
      year = yr,
      all_birds = length(target_birds),
      unseen_fixed = length(
        setdiff(target_birds, fixed_train_birds)
      ),
      unseen_updated = length(
        setdiff(target_birds, updated_train_birds)
      ),
      n_measurements = nrow(target_data)
    )
  }))
}))

print(counts, n = Inf)

write.csv(
  counts,
  "results/tables/bird_counts_2011_2020.csv",
  row.names = FALSE
)
