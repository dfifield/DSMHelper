# Regression test for the 2026-12-29 PlacBay review-page failure: workers
# started on a library without this DSMHelper must not load DSMHelper while
# their library paths are being set, and must end up on this session's paths.
# set.worker.libpaths() does both; a closure whose environment descends from
# the DSMHelper namespace (the old wrapper) loads DSMHelper on the worker as
# soon as it is unserialised, and sending base::.libPaths changes only a copy.
test_that("set.worker.libpaths() sets the paths and loads no DSMHelper", {
  skip_on_cran()
  cl <- parallel::makeCluster(1)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  set.worker.libpaths(cl)
  loaded <- parallel::clusterEvalQ(cl, "DSMHelper" %in% loadedNamespaces())[[1]]
  expect_false(loaded)
  # and the worker now has this session's paths first
  expect_identical(parallel::clusterEvalQ(cl, .libPaths()[1])[[1]], .libPaths()[1])
})

test_that("a wrapper defined under the DSMHelper namespace does load it (why the wrapper went)", {
  skip_on_cran()
  skip_if_not("DSMHelper" %in% loadedNamespaces())
  cl <- parallel::makeCluster(1)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  # The demonstration needs a DSMHelper the worker can load on its default
  # library paths. Without one, unserialising a reference to the namespace
  # does not error: R substitutes the global environment and loads nothing,
  # so there is nothing to show. (On DOBBY that copy was a stale 0.40.1 in the
  # user library, deleted 2026-12-29.)
  skip_if_not(nzchar(parallel::clusterEvalQ(cl, system.file(package = "DSMHelper"))[[1]]),
              "no DSMHelper on the worker's default library paths")
  f <- local(function(p) invisible(.libPaths(p)), envir = new.env(parent = asNamespace("DSMHelper")))
  ok <- tryCatch({ parallel::clusterCall(cl, f, .libPaths()); TRUE }, error = function(e) FALSE)
  skip_if_not(ok, "this worker cannot load DSMHelper at all")
  expect_true(parallel::clusterEvalQ(cl, "DSMHelper" %in% loadedNamespaces())[[1]])
})
