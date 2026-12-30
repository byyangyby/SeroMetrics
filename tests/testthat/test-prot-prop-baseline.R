test_that("protection probabilities use the same default titre baseline", {
  expect_equal(prot_prop(c(5, 10, 20, 40), input.log.trans = FALSE), 0.0375)
  expect_equal(prot_prop(c(40, 80, 160, 320), input.log.trans = FALSE), 0.4375)
  expect_equal(prot_prop(c(10, 20, 40, 80), input.log.trans = FALSE),
               mean(c(0, 0.05, 0.10, 0.30)))
})

test_that("raw and transformed titres use the same fixed anchor", {
  raw <- c(10, 20, 40, 80)
  expect_equal(prot_prop(raw, input.log.trans = FALSE), prot_prop(log2(raw / 10)))
  expect_equal(prot_prop(raw, input.log.trans = FALSE, adj = 5),
               prot_prop(log2(raw / 5), adj = 5))
})

test_that("an explicit transformed anchor overrides the default", {
  raw <- c(5, 10, 20, 40)
  expect_equal(prot_prop(raw, min_titer = -1, input.log.trans = FALSE), 0.1125)
})

test_that("landscape wrapper applies the fixed baseline to each profile", {
  d <- data.frame(id = rep(c("A", "B"), each = 4),
                  titre = c(5, 10, 20, 40, 40, 80, 160, 320),
                  year = rep(2001:2004, 2))
  out <- summarise_landscape(d, part_col = "id", weight_col = "year",
    val_col = "titre", var_trans = FALSE, required_metrics = "Prot_prop")
  expect_equal(out$Prot_prop[match(c("A", "B"), out$id)], c(0.0375, 0.4375))
})
