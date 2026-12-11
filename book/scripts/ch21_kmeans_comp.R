# Recreate Figure 21.1 (k-means versus NNS.part on clustered data) from the
# chapter's code, from the repository root:
# Rscript book/scripts/ch21_kmeans_comp.R
library(NNS)

# Clustered Dataset
g <- 6
set.seed(g)
n <- 100
d <- data.frame(x = unlist(lapply(1:g, function(i) rnorm(n/g, runif(1)*i^2))),
                y = unlist(lapply(1:g, function(i) rnorm(n/g, runif(1)*i^2))))

dir.create("book/images", showWarnings = FALSE)
png("book/images/ch21_kmeans_comp.png", width = 1600, height = 1450, res = 180,
    type = "cairo")
par(mfrow = c(2, 1))
km <- kmeans(d, 3)
plot(d, col = km$cluster, main = paste("k-means (k = ", 3,")", sep = ""),
     cex.main = 2)
points(km$centers, pch = 15, col = 1:3)
invisible(NNS.part(d$x, d$y, order = 3, Voronoi = TRUE, obs.req = 0))
invisible(dev.off())
