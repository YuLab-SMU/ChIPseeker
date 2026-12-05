library(ChIPseeker)

context("bed file")

test_that("parse bed file", {
    files <- getSampleFiles()
    for (i in seq_along(files)) {
        expect_true(is(readPeakFile(files[[i]]), "GRanges"))
    }
})


test_that("readPeakFile preserves MACS XLS coordinate starts", {
    path <- tempfile(fileext=".xls")
    writeLines(c("chr\tstart\tend", "chr1\t8\t10"), path)
    expect_identical(readPeakFile(path, as="data.frame")$start, 8L)
})
