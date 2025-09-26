#' ============================================================================
#' ////////////////////////////////////////////////////////////////////////////
#' (1) make model
#' ////////////////////////////////////////////////////////////////////////////
#' ============================================================================

library(tidyverse)
library(fields) # thin-plate spline

# - create dummy data
set.seed(123)
N <- 100
x_coord  <- runif(N) * 100
y_coord  <- runif(N) * 100
# - enforce some spatiality in predictors
green    <- runif(N)
albedo   <- runif(N)
air_temp <- 2 * green + 1.5 * albedo + rnorm(N) 

df <- data.frame(air_temp, green, albedo, x_coord, y_coord)
ggplot(df) + 
  geom_point(aes(x = x_coord, y = y_coord, fill = air_temp),
             shape = 21) + 
  scale_fill_viridis_c()

# - now make a regular grid
x_pts <- seq(0, 100, by = 1)
y_pts <- seq(0, 100, by = 1)
grid   <- expand.grid(x_coord = x_pts, y_coord = y_pts)

# - 2D spline for GREEN
fit_green <- Tps(cbind(df$x_coord, df$y_coord), df$green)  
green_hat <- as.numeric(predict(fit_green, as.matrix(grid)))

# - 2D spline for ALBEDO
fit_albedo <- Tps(cbind(df$x_coord, df$y_coord), df$albedo)
albedo_hat <- as.numeric(predict(fit_albedo, as.matrix(grid)))

#
grid$green_hat = green_hat
grid$albedo_hat = albedo_hat

# - plot smoothed predictors
ggplot(grid, aes(x = x_coord, y = y_coord, fill = green_hat)) +
  geom_raster() + coord_equal() + labs(fill = "green (smoothed)",
                                       title = "2D spline of GREEN") +
  geom_point(data = df, aes(x = x_coord, y = y_coord, fill = green),
             shape = 21) +
  scale_fill_viridis_c()

# - plot smoothed predictors
ggplot(grid, aes(x = x_coord, y = y_coord, fill = albedo_hat)) +
  geom_raster() + coord_equal() + labs(fill = "albedo (smoothed)",
                                       title = "2D spline of ALBEDO") +
  scale_fill_viridis_c()

