world <- samba_load()

test_that("the bundle loads", {
  expect_equal(length(world), 7674)
  expect_equal(samba_trees(world)[1], "glottolog-asjp")
  expect_true(all(c("bouckaert2025", "upgma-asjp", "nj-asjp") %in% samba_trees(world)))
})

test_that("the golden samples are reproduced exactly (as in Python and WebAssembly)", {
  golden <- utils::read.delim(test_path("golden.tsv"), colClasses = "character", quote = "")
  for (i in seq_len(nrow(golden))) {
    pairs <- strsplit(strsplit(golden$params[i], ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
    params <- stats::setNames(lapply(pairs, function(p) paste(p[-1], collapse = "=")),
                              vapply(pairs, `[`, character(1), 1))
    r <- do.call(samba_sample, c(list(world), params))
    want <- lapply(strsplit(golden$samples[i], "|", fixed = TRUE)[[1]], function(s) strsplit(s, ",", fixed = TRUE)[[1]])
    expect_identical(r$samples, want, info = golden$params[i])
  }
})

test_that("one per genus covers every genus", {
  r <- samba_sample(world, "genus", seed = 1)
  genus <- samba_column(world, "genus")
  expect_equal(length(r$samples[[1]]), 1190)
  expect_equal(length(unique(genus[r$samples[[1]]])), 1190)
})

test_that("parameters translate as in Python", {
  a <- samba_sample(world, "samba-progressive", k = 20, seed = "paper", distance = list(tree = 1, geo = 0.5))
  b <- samba_sample(world, "samba-progressive", k = 20, seed = "paper", distance = "tree,geo*0.5")
  expect_identical(a, b)
  r <- samba_sample(world, "random", k = 10, seed = 3, where = list(macroarea = "Africa"),
                    require = c("grambank", "wals"), max_per_family = 2)
  area <- samba_column(world, "macroarea")[r$samples[[1]]]
  expect_true(all(grepl("Africa", area)))
  expect_match(r$recipe, "require=grambank,wals", fixed = TRUE)
})

test_that("evaluation and errors", {
  r <- samba_sample(world, "genus", k = 50, seed = 2)
  e <- samba_evaluate(world, r$samples[[1]], baseline = 100, seed = 2)
  expect_equal(unname(e["genera"]), 50)
  expect_true(e["genus_coverage_percentile"] > 0.99)
  expect_error(samba_sample(world, "random", k = 5, where = list(macroarea = "Atlantis")), "infeasible")
  expect_error(samba_sample(world, "nonsense", k = 5), "strategy")
  expect_error(samba_evaluate(world, "notalanguage"), "unknown language")
})

test_that("the platform-independent primitives", {
  expect_identical(samba_great_circle_km(59.8586, 17.6389, -33.8688, 151.2093), 15599.763981533932)
})
