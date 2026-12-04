#' Tests for peaks variables and peaks data.

test_that("peaksVariables returns at least mz and intensity", {
    expect_true(all(c("mz", "intensity") %in% peaksVariables(be)))
})

test_that("peaksData", {
    res <- peaksData(be)
    expect_true(is.list(res))
    expect_identical(length(res), length(be))
    m <- res[[length(res)]]
    expect_true(is.matrix(m) | is.data.frame(m))
    expect_equal(colnames(m), c("mz", "intensity"))
    ## m/z values need to be ordered!
    expect_false(is.unsorted(m[, "mz"]))
    if (!isReadOnly(be)) {
        tmp <- be
        vals <- lapply(lengths(res) / 2, function(z)
            cbind(mz = sort(abs(rnorm(z))),
                  intensity = abs(rnorm(z))))
        peaksData(tmp) <- vals
        expect_equal(peaksData(tmp), vals)
    }
})

test_that("peaksData returns a matrix or data.frame", {
    res <- peaksData(be)
    expect_equal(length(res), length(be))
    ok <- vapply(res, function(z) is.matrix(z) | is.data.frame(z), logical(1))
    expect_true(all(ok))
    ## Getting **all** peaks variables
    res <- peaksData(be, peaksVariables(be))
    expect_equal(length(res), length(be))
    ok <- vapply(res, function(z) is.matrix(z) | is.data.frame(z), logical(1))
    expect_true(all(ok))

})

test_that("peaksData columns and peaksVariables match", {
    res <- peaksData(be, peaksVariables(be))
    expect_equal(colnames(res[[1L]]), peaksVariables(be))
})
