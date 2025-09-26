library(tidyverse)
library(mgcv)
library(patchwork)

set.seed(123)
N <- 100
x_coord  <- runif(N) * 100
y_coord  <- runif(N) * 100
XY <- cbind(x_coord, y_coord)

# --- helper: Matérn covariance (ν = 1.5; smooth but not too smooth) -------------
matern32 <- function(d, rho) {
  # ν = 3/2 Matérn: (1 + sqrt(3) d/rho) exp(-sqrt(3) d/rho)
  a <- sqrt(3) * d / rho
  (1 + a) * exp(-a)
}

# --- build covariance matrices for two fields (different ranges) ----------------
D <- as.matrix(dist(XY))
sigma2_g <- 1.0   # process variance for green
sigma2_a <- 1.0   # process variance for albedo
tau2_g   <- 0.05  # nugget (measurement noise)
tau2_a   <- 0.10
rho_g    <- 40    # spatial range (larger => smoother over space)
rho_a    <- 20

Cg <- sigma2_g * matern32(D, rho_g) + diag(tau2_g, N)
Ca <- sigma2_a * matern32(D, rho_a) + diag(tau2_a, N)

# --- simulate Gaussian random fields via Cholesky --------------------------------
# add a tiny jitter for numerical stability if needed
Cg <- Cg + diag(1e-10, N)
Ca <- Ca + diag(1e-10, N)

Lg <- chol(Cg)
La <- chol(Ca)

zg <- as.numeric(t(Lg) %*% rnorm(N))
za <- as.numeric(t(La) %*% rnorm(N))

# map to [0,1] (optional; keeps the "feel" of your original scales)
green  <- (zg - min(zg)) / diff(range(zg))
albedo <- (za - min(za)) / diff(range(za))

# response with *predictor* effects + noise (still non-spatial if you want)
air_temp <- 2 * green + 1.5 * albedo + rnorm(N, sd = 0.5)
df <- tibble(air_temp, green, albedo, x_coord, y_coord)

# create a linear model to recover air_temp prediction
lm1 <- glm(air_temp ~ green + albedo, data = df)
summary(lm1)

# quick look at spatial signal
p1 <- ggplot(df, aes(x_coord, y_coord, fill = green))  + 
  geom_point(size = 2, shape = 21) + coord_equal() +
  scale_fill_viridis_c() + ggtitle("a. Green") + 
  theme(legend.position = 'bottom')

p2 <- ggplot(df, aes(x_coord, y_coord, fill = albedo)) + 
  geom_point(size = 2, shape = 21) + coord_equal() + 
  scale_fill_viridis_c() + ggtitle("b. Albedo") + 
  theme(legend.position = 'bottom')

p3 <- ggplot(df, aes(x_coord, y_coord, fill = air_temp)) + 
  geom_point(size = 2, shape = 21) + coord_equal() + 
  scale_fill_viridis_c() + ggtitle("c. Air temp") + 
  theme(legend.position = 'bottom')

p1 + p2 + p3
ggsave("v1.png", width = 10, height = 4)

# --- fit 2D thin-plate spline smooths (low-rank TPS) ----------------------------
# scale coords for numerics
rngx <- range(df$x_coord); rngy <- range(df$y_coord)
df <- df %>%
  mutate(xs = (x_coord - rngx[1]) / diff(rngx),
         ys = (y_coord - rngy[1]) / diff(rngy))

m_green  <- gam(green  ~ s(xs, ys, bs = "tp", k = 60), data = df, method = "REML")
m_albedo <- gam(albedo ~ s(xs, ys, bs = "tp", k = 60), data = df, method = "REML")

# if "k' index" says k too low, increase k and refit
gam.check(m_green)   
gam.check(m_albedo)
# need to understand this a little more, but seems ok

# --- predict to a regular grid ---------------------------------------------------
x_pts <- seq(0, 100, by = 1)
y_pts <- seq(0, 100, by = 1)
grid  <- expand.grid(x_coord = x_pts, y_coord = y_pts) %>%
  mutate(xs = (x_coord - rngx[1]) / diff(rngx),
         ys = (y_coord - rngy[1]) / diff(rngy))

grid$green_hat  <- predict(m_green,  newdata = grid)
grid$albedo_hat <- predict(m_albedo, newdata = grid)

# plots
p4 <- ggplot(grid, aes(x_coord, y_coord)) +
  geom_point( shape = 3, size = 0.02) + ggtitle("a. Points")

p5 <- ggplot(grid, aes(x_coord, y_coord, fill = green_hat)) +
  geom_raster() +  
  geom_point(data = df, aes( x= x_coord, y =y_coord, fill = green), shape = 21) + 
  scale_fill_viridis_c() + 
  labs(title = "b. Green", fill = "pred")+ 
  theme(legend.position = 'bottom')

p6 <- ggplot(grid, aes(x_coord, y_coord, fill = albedo_hat)) +
  scale_fill_viridis_c() + 
  geom_raster() + 
  geom_point(data = df, aes( x= x_coord, y =y_coord, fill = albedo), shape = 21) + 
  labs(title = "c. Albedo", fill = "pred")+ 
  theme(legend.position = 'bottom')

p4 + p5 + p6
ggsave("v2.png", width = 10, height = 4)

