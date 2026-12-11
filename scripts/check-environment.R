cat("R version:\n")
print(R.version.string)

cat("\nLibrary paths:\n")
print(.libPaths())

cat("\nProject library:\n")
print(renv::paths$library())

cat("\nggplot2 available:\n")
print(requireNamespace("ggplot2", quietly = TRUE))

cat("\nggplot2 location:\n")
print(find.package("ggplot2", quiet = TRUE))
