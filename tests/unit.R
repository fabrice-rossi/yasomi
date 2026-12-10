## RUnit is only suggested: skip the unit tests when it is not installed
if (requireNamespace("RUnit", quietly = TRUE)) {
    library(yasomi)
    library(RUnit)
    testsuite.somgrid <- defineTestSuite("somgrid",dirs="unit",
                                         testFileRegexp="^runitsomgrid.*\\.[rR]$")
    testresult.somgrid <- runTestSuite(testsuite.somgrid)
    printTextProtocol(testresult.somgrid)
}
