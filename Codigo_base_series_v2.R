##############################################################################
## Proyecto EYP3907 — Concentración de MP2,5 en La Florida (2002-2026)      ##
## Código Hito 2 — VERSIÓN 2 (cambios pedidos tras la revisión del profesor)##
##############################################################################
##
## REGISTRO DE CAMBIOS (buscar "[CAMBIO n]" en el código para revisarlos)
##
## [CAMBIO 0] Ruta del CSV: file.choose() reemplazado por un nombre de archivo
##            fijo. file.choose() abre una ventana y falla con Rscript.
## [CAMBIO 1] Obs. 1 del profesor: pulso (intervención) en feb-2023 como
##            regresor xreg en el SARIMA parsimonioso (mod.int). Se prueba
##            si Box-Ljung deja de rechazar en el rezago 15.
## [CAMBIO 2] Obs. 2 del profesor: regresión armónica con tendencia y
##            errores ARMA (Cap. 10) como competidor de otra familia (mod.harm).
## [CAMBIO 3] Modelo final = mod.int (parsimonioso + pulso). mod.ma15 queda
##            solo como comparación: no resuelve el rezago 15 (p = 0,024).
##            Si el profesor prefiere el parsimonioso estricto, cambiar la
##            línea `mod.final <- mod.int` por `mod.final <- mod.100`.
## [CAMBIO 4] Pronósticos, bandas, back-test y tablas usan mod.final y
##            pasan los regresores futuros (xreg) cuando el modelo los tiene.
## [CAMBIO 5] Back-test en una sola función para todos los modelos; la
##            animación (Sys.sleep) queda desactivada.
## [CAMBIO 6] Figuras para el póster: un gráfico por archivo, en Figuras_poster/,
##            con tamaño grande y títulos cortos (obs. 3 del profesor).
##
## Ejecutar desde la carpeta del proyecto (donde está el CSV).

library(lubridate)
library(forecast)
library(LSTS)
library(tseries)
library(lmtest)
library(moments)
library(psych)

##############################################################################
## SEGMENTO 1: Lectura, Agregación Mensual e Imputación en Escala Log       ##
## - Clase 04: Atributos ts() y agregación temporal con aggregate()         ##
## - Clase 20 (Paso 1 y 3): Interpolación KalmanSmooth() y soporte positivo ##
## - Clase 26: Estructura de fechas con lubridate::year() y month()         ##
##############################################################################

## 1.1 Lectura de datos y formato de calendario (Clase 26)
## [CAMBIO 0] Antes: read.csv2(file.choose(), ...). Ahora se lee el CSV de la carpeta
## del proyecto. Si el CSV está en otro lugar, cambiar ruta_csv por la ruta completa.
ruta_csv <- "datos_020101_260823.csv"
if (!file.exists(ruta_csv)) stop("No encuentro ", ruta_csv, ". Revisa getwd().")
MP25 <- read.csv2(ruta_csv, dec = ",", fileEncoding = "Latin1")[, c(1, 3, 4, 5)]

colnames(MP25) <- c("fecha_num", "validados", "preliminares", "no_validados")
psych::headTail(MP25)

MP25$periodo <- as.Date(sprintf("%06d", MP25$fecha_num), format = "%y%m%d")
MP25$year    <- lubridate::year(MP25$periodo)
MP25$month   <- lubridate::month(MP25$periodo)
psych::headTail(MP25)

## Serie auxiliar unificada para contrastar qué midió el sensor en meses sin validar
MP25$sensor_bruto <- ifelse(!is.na(MP25$validados), MP25$validados,
                            ifelse(!is.na(MP25$preliminares), MP25$preliminares,
                                   MP25$no_validados))
psych::headTail(MP25)

## 1.2 Agregación mensual preservando el orden temporal (Clase 04)
M.val   <- aggregate(validados ~ month + year, data = MP25,
                     FUN = mean, na.rm = TRUE, na.action = na.pass)
M.bruto <- aggregate(sensor_bruto ~ month + year, data = MP25,
                     FUN = mean, na.rm = TRUE, na.action = na.pass)
M.val$validados[is.nan(M.val$validados)] <- NA

X.na    <- ts(M.val$validados, start = c(2002, 1), frequency = 12)
X.bruto <- ts(M.bruto$sensor_bruto, start = c(2002, 1), frequency = 12)

sum(is.na(X.na))           ## 14 meses faltantes (ene-sep 2013 y ene-may 2017)
time(X.na)[is.na(X.na)]

## 1.3 Separación Entrenamiento / Validación (10 % más reciente = validación)
## Se hace antes de imputar porque el suavizador de Kalman usa pasado y futuro, lo que filtraría

n_total <- length(X.na)           ## 296 meses totales (ene-2002 a ago-2026)
n_val   <- round(0.10 * n_total)  ## 30 meses (~10%: mar-2024 a ago-2026)
n_train <- n_total - n_val        ## 266 meses (~90%: ene-2002 a feb-2024)
h_val   <- n_val                  ## [CAMBIO 4] h_val se define aquí para usarlo en todo el script

X.na_train <- ts(X.na[1:n_train], start = start(X.na), frequency = 12)
X_val      <- ts(X.na[(n_train + 1):n_total],
                 start = time(X.na)[n_train + 1], frequency = 12)

c(n_total = n_total, n_train = n_train, n_val = n_val)
c(fin_train = time(X.na_train)[n_train], ini_val = time(X_val)[1]) ## 2024.083 y 2024.167
sum(is.na(X_val))   ## debe ser 0: los faltantes están todos en el entrenamiento

## 1.4 Imputación con Suavizador de Kalman en escala log (Clase 20, Paso 1 y 3)
# solo sobre entrenamiento
logX.na   <- log(X.na_train)
media.log <- mean(logX.na, na.rm = TRUE)
W.na      <- logX.na - media.log

fit.na  <- stats::arima(W.na, order = c(1, 0, 0),
                        seasonal = list(order = c(0, 1, 1), period = 12))
ks      <- stats::KalmanSmooth(W.na, fit.na$model)
imp.log <- drop(ks$smooth %*% fit.na$model$Z) + media.log

## X_train es la serie de entrenamiento limpia que se usará el resto del análisis
X_train <- X.na_train
idx.na  <- which(is.na(X.na_train))
X_train[idx.na] <- exp(imp.log[idx.na])

## 1.5 Gráfico de la serie limpia e imputaciones (Clase 20, Paso 1)
par(bty = "n", las = 1, mfrow = c(1, 1))
plot(ts.union(X_train, X_val), plot.type = "single", col = c("gray40", "darkgreen"),
     lwd = 1.5, xlab = "Año", ylab = expression(mu*g/m^3),
     main = "MP2,5 mensual en La Florida (2002-2026): entrenamiento y validación")
points(time(X_train)[idx.na], X.bruto[idx.na], pch = 1,  col = "blue", cex = 1.3)
points(time(X_train)[idx.na], X_train[idx.na], pch = 19, col = "red",  cex = 1.0)
abline(v = time(X_val)[1], lty = 2)
legend("topright",
       legend = c("Entrenamiento (X_train)", "Validación (X_val)",
                  "Imputación (Kalman Smoother)", "Preliminar / no validado"),
       col = c("gray40", "darkgreen", "red", "blue"),
       lty = c(1, 1, NA, NA), pch = c(NA, NA, 19, 1), bty = "n")


##############################################################################
## SEGMENTO 2: Análisis Exploratorio, Box-Cox y Análisis Espectral          ##
## - Clase 04 y 25: Coeficiente de Variación (CV) y Transformación Box-Cox  ##
## - Clase 13 (Paso 3 y 5): Periodograma crudo y suavizado con splines      ##
##############################################################################
## (Sin cambios respecto de la versión original)

## 2.1 Evaluación de heterocedasticidad: Guerrero (~0.55) vs LogLik (0.20) vs Log (0)
lambda_guerrero <- forecast::BoxCox.lambda(X_train, method = "guerrero") ## ~ 0.55
lambda_loglik   <- forecast::BoxCox.lambda(X_train, method = "loglik")   ## = 0.20
c(Guerrero = lambda_guerrero, LogLik = lambda_loglik)

cov.fn <- function(x) sd(x)/mean(x)
X_cv <- window(X_train, end = c(2023, 12)) ## Último año calendario completo en X_train
X.bc <- forecast::BoxCox(X_cv, lambda = lambda_loglik)
Y_cv <- log(X_cv)
Y    <- log(X_train) ## Serie de entrenamiento completa (266 meses) para modelar

par(bty = "n", las = 1, mfrow = c(1, 3))
plot(aggregate(X_cv ~ trunc(time(X_cv)), FUN = cov.fn), type = "o", pch = 20,
     ylim = c(0, 0.6), ylab = "CV", xlab = "Año", main = "CV escala original (lambda = 1)")
plot(aggregate(X.bc ~ trunc(time(X.bc)), FUN = cov.fn), type = "o", pch = 20,
     ylim = c(0, 0.6), ylab = "CV", xlab = "Año", main = "CV Box-Cox (LogLik = 0.20)")
plot(aggregate(Y_cv ~ trunc(time(Y_cv)), FUN = cov.fn), type = "o", pch = 20,
     ylim = c(0, 0.6), ylab = "CV", xlab = "Año", main = "CV escala log (lambda = 0)")

## 2.2 Firma estacional: ACF, PACF y Periodograma suavizado (Clase 13 Paso 5 y Clase 22)
par(bty = "n", las = 1, mfrow = c(1, 3))
acf(c(Y),  lag.max = 48, main = "ACF de log(MP2,5)")
pacf(c(Y), lag.max = 48, main = "PACF de log(MP2,5)")

P0 <- LSTS::periodogram(c(Y), plot = FALSE)
P1 <- LSTS::smooth.periodogram(c(Y), spar = 0.5, plot = FALSE)
plot(P0$lambda, P0$periodogram, type = "h", col = "gray60",
     xlab = expression(omega), ylab = expression(I(omega)), main = "Periodograma de log(MP2,5)")
lines(P1$lambda, P1$smooth.periodogram, col = "blue", lwd = 2)
abline(v = 2*pi*(1:6)/12, lty = 3, col = "red")
legend("topright", legend = c("Periodograma", "Spline suavizado", "Armónicos s=12"),
       col = c("gray60", "blue", "red"), lty = c(1, 1, 3), lwd = c(1, 2, 1), bty = "n")

freq_peak <- P0$lambda[which.max(P0$periodogram)]
c(Frecuencia = freq_peak, Periodo_meses = 2*pi / freq_peak) ## omega = 0.5196 -> 12.09 meses (grilla 2*pi*j/266, j = 22)


##############################################################################
## SEGMENTO 3: Estacionariedad y Orden de Diferenciación                    ##
## - Clase 21 (Paso 2): Test de raíz unitaria ADF y ndiffs (ADF, KPSS, PP)  ##
## - Clase 22 (Paso 3): Primero diferencia estacional (nsdiffs), luego reg. ##
##############################################################################
## (Sin cambios respecto de la versión original)

forecast::nsdiffs(Y)                        ## D = 1 -> aplicamos (1 - B^12)
d12.Y <- diff(Y, lag = 12)

forecast::ndiffs(d12.Y, test = "adf")       ## d = 0
forecast::ndiffs(d12.Y, test = "kpss")      ## d = 0
forecast::ndiffs(d12.Y, test = "pp")        ## d = 0
tseries::adf.test(d12.Y)                    ## ADF = -5.42, p-valor < 0.01 -> estacionaria

par(bty = "n", las = 1, mfrow = c(1, 3))
plot(d12.Y, ylab = "", xlab = "Año", col = "gray40", main = expression((1 - B^12)*log(X[t])))
abline(h = mean(d12.Y), col = "red", lty = 2)
acf(c(d12.Y), lag.max = 48, main = "ACF tras dif. estacional")

aux12 <- LSTS::periodogram(c(d12.Y), plot = FALSE)
plot(aux12$periodogram ~ aux12$lambda, type = "l", col = "gray40",
     xlab = expression(omega), ylab = "", main = "Periodograma tras (1 - B^12)")
abline(v = 2*pi*(1:6)/12, lty = 3, col = "red")


##############################################################################
## SEGMENTO 4: Estimación, Depuración (Clase 26) y Diagnóstico de Residuos  ##
## - Clase 14 (Paso 1) y 15 (Paso 4): AIC/BIC e inferencia asintótica MLE   ##
## - Clase 25 (Paso 4-5) y 26 (Paso 2-3): Drift, fixed y rezagos aislados   ##
## - Clase 26 (Moraleja) y Cap. 10: intervenciones (xreg) y regresión       ##
## - Clase 03 (Paso 3) y 17-18: Normalidad, outliers y efecto ARCH en res^2 ##
##############################################################################

## 4.1 Ajuste de modelos competidores en escala log (lambda = 0)
mod.airline  <- forecast::Arima(X_train, order = c(0,1,1), seasonal = c(0,1,1), lambda = 0)
mod.sobredif <- forecast::Arima(X_train, order = c(1,1,1), seasonal = c(0,1,1), lambda = 0)
mod.101      <- forecast::Arima(X_train, order = c(1,0,1), seasonal = c(0,1,1),
                                include.drift = TRUE, lambda = 0)

## Depuración 1 (Clase 26, Paso 2): sacamos ma1 por no ser significativo (p = 0.43)
mod.100      <- forecast::Arima(X_train, order = c(1,0,0), seasonal = c(0,1,1),
                                include.drift = TRUE, lambda = 0)

## [CAMBIO 1] Obs. 1 del profesor: antes de agregar rezagos, incorporar la
## intervención de feb-2023 (incendios forestales, Z = +3.89 en el diagnóstico).
## Pulso = 1 solo en feb-2023 (posición 254 de X_train), 0 en el resto.
pulso.train <- as.numeric(cycle(X_train) == 2 & floor(time(X_train) + 1e-6) == 2023)
pulso.val   <- rep(0, h_val)            ## en validación no hay pulso
pulso.full  <- c(pulso.train, pulso.val)  ## serie completa (entrenamiento + validación)

mod.int <- forecast::Arima(X_train, order = c(1,0,0), seasonal = c(0,1,1),
                           include.drift = TRUE, lambda = 0, xreg = pulso.train)
## Revisar: el coeficiente de xreg debe ser significativo y el AICc debe bajar.
## Pregunta clave: ¿Box-Ljung deja de rechazar en el rezago 15? (en la prueba: p = 0.003, NO)

## Depuración 2 (Clase 26, Paso 3) — COMPARACIÓN, no modelo final.
## [CAMBIO 3] El profesor indicó que MA(15) no resuelve el problema (p = 0,024 en lag 15).
## Se conserva solo para comparar.
fixed.15 <- c(NA, rep(0, 14), NA, NA, NA)
mod.ma15 <- forecast::Arima(X_train, order = c(1,0,15), seasonal = c(0,1,1),
                            include.drift = TRUE, lambda = 0, fixed = fixed.15)

## [CAMBIO 2] Obs. 2 del profesor: competidor de otra familia. Regresión armónica con
## tendencia + errores ARMA (Cap. 10). Sin diferencia estacional: la estacionalidad entra
## como senos y cosenos (fourier) y los errores siguen un ARMA (auto.arima elige el orden).
K <- 6                                   ## máximo permitido: s/2 = 6 con s = 12
xr.tr <- cbind(tendencia = seq_along(X_train), forecast::fourier(X_train, K = K))
xr.va <- cbind(tendencia = n_train + seq_len(h_val), forecast::fourier(X_train, K = K, h = h_val))
xr_full <- rbind(xr.tr, xr.va)           ## regresores de toda la serie (para back-test)
mod.harm <- forecast::auto.arima(X_train, xreg = xr.tr, lambda = 0, d = 0, seasonal = FALSE)
## Nota: su AICc NO es comparable con los modelos con diferencia estacional (otra verosimilitud).
## El criterio para compararlo es la validación y el back-test.

lmtest::coeftest(mod.100)  ## Parsimonioso (BIC óptimo)
lmtest::coeftest(mod.int)  ## [CAMBIO 1] Parsimonioso + pulso feb-2023
lmtest::coeftest(mod.ma15) ## Comparación (no final)

## 4.2 Tabla comparativa: Criterios de Información y Box-Ljung (en lag 12, 15 y 24)
resumen_mod <- function(m) {
  r <- residuals(m)
  c(AIC    = m$aic,
    AICc   = m$aicc,
    BIC    = m$bic,
    p_BL12 = Box.test(r, lag = 12, type = "Ljung")$p.value,
    p_BL15 = Box.test(r, lag = 15, type = "Ljung")$p.value,
    p_BL24 = Box.test(r, lag = 24, type = "Ljung")$p.value)
}

tabla.modelos <- rbind(
  Airline_011_011      = resumen_mod(mod.airline),
  Sobredif_111_011     = resumen_mod(mod.sobredif),
  SARIMA_101_drift     = resumen_mod(mod.101),
  SARIMA_100_drift     = resumen_mod(mod.100),
  Pulso_feb23_FINAL    = resumen_mod(mod.int),     ## [CAMBIO 1/3] modelo final
  MA15_comparacion     = resumen_mod(mod.ma15),    ## [CAMBIO 3] no resuelve lag 15
  Armonico_ARMA        = resumen_mod(mod.harm)     ## [CAMBIO 2] competidor
)
print(round(tabla.modelos, 3))

## 4.3 Diagnóstico de residuos e identificación de valores atípicos
## [CAMBIO 3] Modelo final = mod.int. Si se prefiere el parsimonioso estricto: mod.100.
mod.final <- mod.int
res       <- c(residuals(mod.final))
res.std   <- res / sqrt(mod.final$sigma2)

## Detección de outliers en entrenamiento (|Z| > 2.5) con el modelo final.
## [CAMBIO 1] Con el pulso incluido, feb-2023 ya no debería aparecer; revisar la lista.
idx.out <- which(abs(res.std) > 2.5)
data.frame(Fecha = sprintf("%d-%02d", M.val$year[idx.out], M.val$month[idx.out]),
           MP25_ugm3 = round(X_train[idx.out], 2),
           Z_residuo = round(res.std[idx.out], 2))

## Removemos los outliers detectados (idx.out) en un vector res.clean para que el
## QQ-plot y el histograma no se distorsionen:
res.clean <- res[-idx.out]

## (a) Causalidad e invertibilidad (Clase 09 y 26)
par(bty = "n", las = 1, mfrow = c(1, 1))
plot(mod.final)

## (b) Box-Ljung rezago a rezago: comparación de modelos (Clase 26, Paso 3)
LSTS::ts.diag(c(residuals(mod.100)),  lag = 24)
LSTS::ts.diag(c(residuals(mod.int)),  lag = 24)   ## [CAMBIO 1] final
LSTS::ts.diag(c(residuals(mod.ma15)), lag = 24)   ## comparación
LSTS::ts.diag(c(residuals(mod.harm)), lag = 24)   ## [CAMBIO 2] competidor

## (c) Normalidad (sin los outliers) y ARCH en res^2 (Clase 03, 17 y 18)
par(bty = "n", las = 1, mfrow = c(2, 2))
hist(res.clean, breaks = 25, freq = FALSE, col = "gray90", border = "white",
     main = "Distribución de residuos vs Normal", xlab = "Residuos")
lines(density(res.clean), lwd = 2)
curve(dnorm(x, mean = mean(res.clean), sd = sd(res.clean)), add = TRUE, col = "red", lwd = 2)

qqnorm(res.clean, pch = 20, col = "gray40", main = "QQ-plot Normal de residuos")
qqline(res.clean, col = "red", lwd = 2)

acf(res,   lag.max = 24, ylim = c(-0.5, 1), lwd = 2, main = expression("ACF de "*hat(e)[t]))
acf(res^2, lag.max = 24, ylim = c(-0.5, 1), lwd = 2, main = expression("ACF de "*hat(e)[t]^2*" (Efecto ARCH)"))

cat(sprintf("Asimetría: %.3f (Normal = 0)\n", moments::skewness(res.clean)))
cat(sprintf("Curtosis:  %.3f (Normal = 3)\n", moments::kurtosis(res.clean)))
c(p_Shapiro_Normalidad = shapiro.test(res.clean)$p.value,
  p_BoxLjung_res_24    = Box.test(res,   lag = 24, type = "Ljung")$p.value,
  p_BoxLjung_ARCH_12   = Box.test(res^2, lag = 12, type = "Ljung")$p.value,
  p_BoxLjung_ARCH_24   = Box.test(res^2, lag = 24, type = "Ljung")$p.value)


##############################################################################
## SEGMENTO 5: Validación Fuera de Muestra, Bandas de Predicción y Back-test##
## - Clase 20 (Paso 2-3): Bandas de predicción asimétricas con lambda = 0   ##
## - Clase 25 (Paso 4-5) y Clase 26 (Paso 4): Pronóstico sobre X_val y bt() ##
## - Clase 21 (Paso 4) y Clase 22 (Paso 5): Back-test móvil a H = 12 pasos  ##
##############################################################################

## Serie completa (entrenamiento limpio + validación) para graficar
X_completa <- ts(c(X_train, X_val), start = start(X_train), frequency = 12)

## 5.1 Pronóstico sobre validación con bandas al 95 %
## [CAMBIO 4] Los modelos con regresores reciben sus xreg futuros:
## pulso = 0 en validación (pulso.val) y xr.va para la armónica.
pre.final    <- forecast::forecast(mod.final, xreg = pulso.val, h = h_val, level = 95)
pre.sobredif <- forecast::forecast(mod.sobredif, h = h_val, level = 95)   ## contraste de bandas
pre.harm     <- forecast::forecast(mod.harm, xreg = xr.va, h = h_val, level = 95)

## (a) Serie completa con ajuste y pronóstico  [CAMBIO 6: ver figura en el Segmento 6]
par(bty = "n", las = 1, mfrow = c(1, 2))
plot(pre.final, main = "Pronóstico final (2002-2026)",
     xlab = "Año", ylab = expression(mu*g/m^3), shadecols = "lightblue")
lines(X_completa, col = "gray30", lwd = 1)
lines(pre.final$fitted, col = "red", lwd = 1)
abline(v = time(X_val)[1], lty = 2)

plot(pre.final, xlim = c(2022, 2026.8), ylim = c(5, 65),
     main = "Zoom validación (mar-2024 a ago-2026)",
     xlab = "Año", ylab = expression(mu*g/m^3), shadecols = "lightblue")
lines(X_train, col = "gray40", lwd = 1.2)
lines(X_val,   col = "darkgreen", lwd = 1.8)
lines(as.numeric(time(X_val)), as.numeric(pre.final$mean), col = "blue", lwd = 1.8)
abline(v = time(X_val)[1], lty = 2)
legend("topleft",
       legend = c("Observado validación (X_val)", "Pronóstico (media)", "Banda IC 95%"),
       col = c("darkgreen", "blue", "lightblue"), lty = 1, lwd = c(1.8, 1.8, 8), bty = "n")

## (b) Bandas: d = 0 con drift/pulso vs d = 1 (sobrediferenciado)
par(bty = "n", las = 1, mfrow = c(1, 1))
plot(X_val, col = "darkgreen", lwd = 2, ylim = c(5, 75),
     xlab = "Año", ylab = expression(mu*g/m^3),
     main = "Bandas 95% en validación: final vs d = 1")
lines(pre.final$mean,     col = "blue", lwd = 2)
lines(pre.final$lower,    col = "blue", lty = 2, lwd = 1.5)
lines(pre.final$upper,    col = "blue", lty = 2, lwd = 1.5)
lines(pre.sobredif$lower, col = "red",  lty = 3, lwd = 1.5)
lines(pre.sobredif$upper, col = "red",  lty = 3, lwd = 1.5)
legend("topleft",
       legend = c("X_val observado", "IC 95% final (d=0)", "IC 95% sobredif. (d=1)"),
       col = c("darkgreen", "blue", "red"), lty = c(1, 2, 3), lwd = 2, bty = "n")

## (c) Métricas en validación (RMSE, MAE, MAPE, cobertura 95 %)
## [CAMBIO 4] bt() ahora acepta xr (regresores futuros) para los modelos que los usan.
bt <- function(m, xr = NULL) {
  p <- forecast::forecast(m, xreg = xr, h = h_val, level = 95)
  c(RMSE      = sqrt(mean((X_val - p$mean)^2)),
    MAE       = mean(abs(X_val - p$mean)),
    MAPE      = 100 * mean(abs(X_val - p$mean) / X_val),
    cobertura = 100 * mean(X_val >= p$lower & X_val <= p$upper))
}

tabla.validacion <- rbind(
  Airline_011_011      = bt(mod.airline),
  Sobredif_111_011     = bt(mod.sobredif),
  SARIMA_101_drift     = bt(mod.101),
  SARIMA_100_drift     = bt(mod.100),
  Pulso_feb23_FINAL    = bt(mod.int, pulso.val),
  MA15_comparacion     = bt(mod.ma15),
  Armonico_ARMA        = bt(mod.harm, xr.va)
)
print(round(tabla.validacion, 2))

## ¿Qué mes de validación se sale de la banda del 95 %? (modelo final)
fuera.banda <- which(X_val < pre.final$lower | X_val > pre.final$upper)
data.frame(
  Fecha     = sprintf("%d-%02d", M.val$year[n_train + fuera.banda], M.val$month[n_train + fuera.banda]),
  Observado = round(X_val[fuera.banda], 2),
  Predicho  = round(pre.final$mean[fuera.banda], 2),
  LI_95     = round(pre.final$lower[fuera.banda], 2),
  LS_95     = round(pre.final$upper[fuera.banda], 2)
)

##############################################################################
## 5.2 Back-test móvil: pronosticar a 12 meses a medida que llega la data   ##
##     (Ref: Clase 21 Paso 4 y Clase 22 Paso 5)                             ##
##############################################################################
## [CAMBIO 5] Una sola función para todos los modelos. Cada origen reajusta
## el modelo con la data disponible hasta ese momento (sin reestimar parámetros:
## model = ...) y pronostica H meses con los regresores correspondientes.

H        <- 12
N        <- length(X_completa)
origenes <- which(seq_len(N) >= n_train & seq_len(N) < N)

## Extrae filas (matriz) o elementos (vector) de un regresor; NULL si no hay regresor
ext <- function(x, idx) {
  if (is.null(x)) return(NULL)
  if (is.matrix(x)) x[idx, , drop = FALSE] else x[idx]
}
Xk <- function(k) window(X_completa, end = time(X_completa)[k])

backtest <- function(mod, xr = NULL) {
  err <- pct <- cub <- matrix(NA, length(origenes), H)
  for (i in seq_along(origenes)) {
    k     <- origenes[i]
    m     <- min(H, N - k)
    fit.k <- forecast::Arima(Xk(k), model = mod, xreg = ext(xr, 1:k))
    p     <- forecast::forecast(fit.k, xreg = ext(xr, (k + 1):(k + m)), h = m, level = 95)
    obs   <- X_completa[(k + 1):(k + m)]
    err[i, 1:m] <- obs - p$mean
    pct[i, 1:m] <- 100 * err[i, 1:m] / obs
    cub[i, 1:m] <- obs >= p$lower & obs <= p$upper
  }
  list(err = err, pct = pct, cub = cub)
}

bt.final <- backtest(mod.final, pulso.full)  ## [CAMBIO 1] final
bt.100   <- backtest(mod.100)                ## parsimonioso sin pulso
bt.ma15  <- backtest(mod.ma15)               ## comparación
bt.harm  <- backtest(mod.harm, xr_full)     ## [CAMBIO 2] competidor

## Resumen agregado (todos los horizontes)
resumen.bt <- function(b) c(
  RMSE      = sqrt(mean(b$err^2, na.rm = TRUE)),
  MAPE      = mean(abs(b$pct), na.rm = TRUE),
  cobertura = 100 * mean(b$cub, na.rm = TRUE))
tabla.bt <- rbind(
  Pulso_feb23_FINAL = resumen.bt(bt.final),
  SARIMA_100_drift  = resumen.bt(bt.100),
  MA15_comparacion  = resumen.bt(bt.ma15),
  Armonico_ARMA     = resumen.bt(bt.harm))
print(round(tabla.bt, 2))

## Resumen por horizonte h = 1..12 del modelo final
res.bt <- data.frame(
  h         = 1:H,
  RMSE      = sqrt(colMeans(bt.final$err^2, na.rm = TRUE)),
  MAE       = colMeans(abs(bt.final$err), na.rm = TRUE),
  MAPE      = colMeans(abs(bt.final$pct), na.rm = TRUE),
  cobertura = colMeans(bt.final$cub, na.rm = TRUE)
)
print(round(res.bt, 3))

## Gráficos del back-test según h (modelo final), como en la versión original.
## [CAMBIO 5] Cada gráfico va separado (antes eran dos paneles en una sola ventana).
## Gráfico 5.2a: error (RMSE) vs horizonte
par(bty = "n", las = 1, mfrow = c(1, 1))
plot(res.bt$h, res.bt$RMSE, type = "b", pch = 20, col = "blue",
     xlab = "Horizonte h (meses)", ylab = "RMSE", main = "Error de pronóstico vs horizonte")

## Gráfico 5.2b: cobertura de la banda 95% vs horizonte
par(bty = "n", las = 1, mfrow = c(1, 1))
plot(res.bt$h, res.bt$cobertura, type = "b", pch = 20, col = "darkgreen", ylim = c(0, 1),
     xlab = "Horizonte h (meses)", ylab = "Cobertura banda 95%", main = "Calibración del IC 95%")
abline(h = 0.95, col = "red", lty = 2)

## Animación del back-test (DESACTIVADA para el póster; cambiar a TRUE para verla)
cuadro <- function(i) {
  k <- origenes[i]
  fit.k <- forecast::Arima(Xk(k), model = mod.final, xreg = ext(pulso.full, 1:k))
  p <- forecast::forecast(fit.k, xreg = ext(pulso.full, (k + 1):(k + min(H, N - k))),
                          h = min(H, N - k), level = 95)
  plot(p, xlim = c(2021, 2026.8), ylim = c(5, 65),
       main = sprintf("Back-test — origen %d-%02d", floor(time(X_completa)[k] + 1e-6), cycle(X_completa)[k]),
       bty = "n", las = 1, font.main = 1, xlab = "Año", ylab = expression(mu*g/m^3))
  lines(X_completa, col = "gray40", lwd = 1.5)
  abline(v = time(X_completa)[k], lty = 3)
}
if (FALSE) {
  for (i in seq_along(origenes)) { cuadro(i); Sys.sleep(0.10) }
}

##############################################################################
## 5.3 Corrección por sesgo log-normal (biasadj = TRUE)                      ##
##     y comparación con pronóstico a 1 paso (h = 1) en validación          ##
##############################################################################

pre.final.media <- forecast::forecast(mod.final, xreg = pulso.val, h = h_val,
                                      level = 95, biasadj = TRUE)
fit.val.1paso   <- forecast::Arima(X_completa, model = mod.final, xreg = pulso.full)
pred.1paso      <- window(fit.val.1paso$fitted, start = start(X_val))

metricas <- function(pred) {
  c(RMSE = sqrt(mean((X_val - pred)^2)),
    MAE  = mean(abs(X_val - pred)),
    MAPE = 100 * mean(abs(X_val - pred) / X_val))
}
round(rbind(
  Proyeccion_30m_Mediana = metricas(pre.final$mean),
  Proyeccion_30m_Media   = metricas(pre.final.media$mean),
  Un_Paso_h1             = metricas(pred.1paso)
), 2)

par(bty = "n", las = 1, mfrow = c(1, 1))
plot(pre.final.media, xlim = c(2022, 2026.8), ylim = c(5, 60),
     main = "Validación (mar-2024 a ago-2026): Proyección a 30 meses vs Pronóstico a 1 paso (h = 1)",
     xlab = "Año", ylab = expression(mu*g/m^3), shadecols = "lightblue")
lines(X_val, col = "darkgreen", lwd = 2)
lines(pre.final.media$mean, col = "blue", lwd = 2)
lines(pred.1paso, col = "darkorange", lwd = 1.8, lty = 2)
abline(v = time(X_val)[1], lty = 2)
legend("topleft",
       legend = c("Observado (X_val)",
                  "Proyección h=1..30 (Media, biasadj=TRUE)",
                  "Pronóstico a 1 paso (h=1, reacción AR1)",
                  "Banda IC 95%"),
       col = c("darkgreen", "blue", "darkorange", "lightblue"),
       lty = c(1, 1, 2, 1), lwd = c(2, 2, 1.8, 8), bty = "n")


##############################################################################
## SEGMENTO 6: Figuras para el póster  [CAMBIO 6]                           ##
## Obs. 3 del profesor: pocas figuras, grandes y legibles. Una figura por   ##
## archivo, en la carpeta Figuras_poster/. Son las 3 pedidas: pronóstico   ##
## con IC, diagnóstico y back-test.                                          ##
##############################################################################

dir.create("Figuras_poster", showWarnings = FALSE)

## Figura 1: pronóstico con intervalos (zoom a validación)
png("Figuras_poster/fig1_pronostico_IC95.png", width = 2400, height = 1200, res = 200)
par(bty = "n", las = 1, cex.main = 1.4, cex.lab = 1.3, cex.axis = 1.2, mar = c(4.5, 4.8, 3, 1))
plot(pre.final, xlim = c(2021, 2026.8), ylim = c(5, 65),
     main = "Pronóstico con IC 95 % (validación)",
     xlab = "Año", ylab = expression(mu*g/m^3), shadecols = "lightblue")
lines(X_val, col = "darkgreen", lwd = 2.5)
abline(v = time(X_val)[1], lty = 2)
legend("topleft", legend = c("Observado", "Pronóstico", "IC 95 %"),
       col = c("darkgreen", "blue", "lightblue"), lty = 1, lwd = c(2.5, 2.5, 8), bty = "n")
dev.off()

## Figura 2: diagnóstico del modelo final (4 paneles grandes)
lags <- 1:24
pv   <- sapply(lags, function(l) Box.test(res, lag = l, type = "Ljung")$p.value)
png("Figuras_poster/fig2_diagnostico.png", width = 2400, height = 2000, res = 200)
par(mfrow = c(2, 2), bty = "n", las = 1, cex.main = 1.3, cex.lab = 1.2, cex.axis = 1.1,
    mar = c(4.5, 4.5, 3, 1))
acf(res, lag.max = 24, main = "ACF de residuos")
plot(lags, pv, type = "b", pch = 20, ylim = c(0, 1), xlab = "Rezago", ylab = "p-valor",
     main = "Box-Ljung por rezago")
abline(h = 0.05, col = "red", lty = 2)
hist(res.clean, breaks = 25, freq = FALSE, col = "gray90", border = "white",
     main = "Residuos vs Normal", xlab = "Residuos")
curve(dnorm(x, mean = mean(res.clean), sd = sd(res.clean)), add = TRUE, col = "red", lwd = 2)
qqnorm(res.clean, pch = 20, col = "gray40", main = "QQ-plot Normal")
qqline(res.clean, col = "red", lwd = 2)
dev.off()

## Figura 3: back-test — error y cobertura según horizonte (modelo final vs alternativas)
png("Figuras_poster/fig3_backtest.png", width = 2400, height = 1200, res = 200)
rmse_h <- function(b) sqrt(colMeans(b$err^2, na.rm = TRUE))
cov_h  <- function(b) colMeans(b$cub, na.rm = TRUE)
par(mfrow = c(1, 2), bty = "n", las = 1, cex.main = 1.4, cex.lab = 1.3, cex.axis = 1.2,
    mar = c(4.5, 4.8, 3, 1))
plot(1:H, rmse_h(bt.final), type = "b", pch = 20, lwd = 2, col = "blue", ylim = range(c(rmse_h(bt.final), rmse_h(bt.harm))),
     xlab = "Horizonte h (meses)", ylab = expression(RMSE~(mu*g/m^3)), main = "Error vs horizonte")
lines(1:H, rmse_h(bt.harm), type = "b", pch = 1, lwd = 2, col = "gray50")
legend("topleft", legend = c("Final (pulso)", "Armónica"), col = c("blue", "gray50"), pch = c(20, 1), lwd = 2, bty = "n")
plot(1:H, cov_h(bt.final), type = "b", pch = 20, lwd = 2, col = "darkgreen", ylim = c(0, 1),
     xlab = "Horizonte h (meses)", ylab = "Cobertura IC 95 %", main = "Calibración del IC 95 %")
abline(h = 0.95, col = "red", lty = 2)
dev.off()

cat("\nFiguras guardadas en: ", normalizePath("Figuras_poster"), "\n")
