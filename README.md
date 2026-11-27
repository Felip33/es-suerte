# ¿Es suerte?

Página para comprobar si el resultado de un backtest se distingue de la suerte. Todo se calcula en el navegador: el archivo no se envía a ningún servidor.

Acepta un CSV propio (`fecha` + `retorno`, `capital` o `posicion` en SOL), resultados de Freqtrade (.json o .zip) y operaciones de Jesse.
Pruebas: intervalo del Sharpe por bootstrap de bloques, probabilidad de Sharpe positivo, Deflated Sharpe según los intentos declarados y, con posiciones en SOL, un placebo.

No revisa el código ni los costos de la estrategia. No es una recomendación de inversión.
