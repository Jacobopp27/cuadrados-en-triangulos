# Puntos en el espacio: resultados

**El problema.** Poner n puntos en el espacio de modo que estén lo más parejos posible:
que la pareja más alejada no esté mucho más lejos que la pareja más cercana.
El número que se compara es r² = (distancia mayor ÷ distancia menor)²; **más pequeño es mejor**.

**La tabla pública.** El profesor Erich Friedman lleva la tabla de mejores resultados conocidos:
<https://erich-friedman.github.io/packing/maxmin3/>. Hasta el 1 de diciembre de 2026 llegaba hasta n = 50.

**Lo que hicimos.**
- n = 15 a 40: igualamos exactamente todos los valores publicados (ninguna mejora).
- n = 51 a 90: valores nuevos, enviados a Friedman el 1 de diciembre de 2026. Friedman respondió que sus tablas
  terminan en n = 50 por decisión suya, así que no los publicará; quedan registrados aquí como referencia pública.
- Una segunda ronda mejoró 12 de los 19 casos menos firmes. "Sólido" = al menos dos búsquedas independientes llegaron al mismo valor.

En los dibujos, las líneas celestes unen las parejas más cercanas y las rojas las más alejadas.

| n | r² | forma | estado | archivos |
|---|---|---|---|---|
| 51 | 12.45151 | sin simetría | ✅ sólido | [ver](imagenes/mm51.png) · [coordenadas](coordenadas/n51_coordinates.txt) |
| 52 | 12.65333 | sin simetría | ✅ sólido | [ver](imagenes/mm52.png) · [coordenadas](coordenadas/n52_coordinates.txt) |
| 53 | 12.81992 | sin simetría | ✅ sólido | [ver](imagenes/mm53.png) · [coordenadas](coordenadas/n53_coordinates.txt) |
| 54 | 12.95081 | sin simetría | ✅ sólido | [ver](imagenes/mm54.png) · [coordenadas](coordenadas/n54_coordinates.txt) |
| 55 | 13.26496 | simetría de giro de 1/3 | ✅ sólido | [ver](imagenes/mm55.png) · [coordenadas](coordenadas/n55_coordinates.txt) |
| 56 | 13.45165 | sin simetría | ✅ sólido | [ver](imagenes/mm56.png) · [coordenadas](coordenadas/n56_coordinates.txt) |
| 57 | 13.62404 | sin simetría | ✅ sólido | [ver](imagenes/mm57.png) · [coordenadas](coordenadas/n57_coordinates.txt) |
| 58 | 13.76875 | sin simetría | ✅ sólido | [ver](imagenes/mm58.png) · [coordenadas](coordenadas/n58_coordinates.txt) |
| 59 | 13.90115 | sin simetría | ✅ sólido | [ver](imagenes/mm59.png) · [coordenadas](coordenadas/n59_coordinates.txt) |
| 60 | 14.05760 | sin simetría | ⚠️ podría mejorarse · mejorado después del envío | [ver](imagenes/mm60.png) · [coordenadas](coordenadas/n60_coordinates.txt) |
| 61 | 14.08829 | simetría de giro de 1/3 | ✅ sólido | [ver](imagenes/mm61.png) · [coordenadas](coordenadas/n61_coordinates.txt) |
| 62 | 14.35887 | sin simetría | ✅ sólido | [ver](imagenes/mm62.png) · [coordenadas](coordenadas/n62_coordinates.txt) |
| 63 | 14.67379 | sin simetría | ✅ sólido | [ver](imagenes/mm63.png) · [coordenadas](coordenadas/n63_coordinates.txt) |
| 64 | 14.85560 | sin simetría | ✅ sólido | [ver](imagenes/mm64.png) · [coordenadas](coordenadas/n64_coordinates.txt) |
| 65 | 15.05230 | sin simetría | ✅ sólido | [ver](imagenes/mm65.png) · [coordenadas](coordenadas/n65_coordinates.txt) |
| 66 | 15.21992 | sin simetría | ✅ sólido · mejorado después del envío | [ver](imagenes/mm66.png) · [coordenadas](coordenadas/n66_coordinates.txt) |
| 67 | 15.37885 | sin simetría | ✅ sólido | [ver](imagenes/mm67.png) · [coordenadas](coordenadas/n67_coordinates.txt) |
| 68 | 15.58448 | sin simetría | ✅ sólido | [ver](imagenes/mm68.png) · [coordenadas](coordenadas/n68_coordinates.txt) |
| 69 | 15.75197 | sin simetría | ✅ sólido | [ver](imagenes/mm69.png) · [coordenadas](coordenadas/n69_coordinates.txt) |
| 70 | 15.92378 | sin simetría | ✅ sólido | [ver](imagenes/mm70.png) · [coordenadas](coordenadas/n70_coordinates.txt) |
| 71 | 16.15086 | sin simetría | ✅ sólido · mejorado después del envío | [ver](imagenes/mm71.png) · [coordenadas](coordenadas/n71_coordinates.txt) |
| 72 | 16.36818 | sin simetría | ✅ sólido · mejorado después del envío | [ver](imagenes/mm72.png) · [coordenadas](coordenadas/n72_coordinates.txt) |
| 73 | 16.53424 | sin simetría | ✅ sólido | [ver](imagenes/mm73.png) · [coordenadas](coordenadas/n73_coordinates.txt) |
| 74 | 16.72361 | sin simetría | ✅ sólido | [ver](imagenes/mm74.png) · [coordenadas](coordenadas/n74_coordinates.txt) |
| 75 | 16.95302 | sin simetría | ✅ sólido | [ver](imagenes/mm75.png) · [coordenadas](coordenadas/n75_coordinates.txt) |
| 76 | 17.11894 | sin simetría | ✅ sólido | [ver](imagenes/mm76.png) · [coordenadas](coordenadas/n76_coordinates.txt) |
| 77 | 17.31192 | sin simetría | ✅ sólido | [ver](imagenes/mm77.png) · [coordenadas](coordenadas/n77_coordinates.txt) |
| 78 | 17.47095 | sin simetría | ✅ sólido | [ver](imagenes/mm78.png) · [coordenadas](coordenadas/n78_coordinates.txt) |
| 79 | 17.69421 | sin simetría | ✅ sólido | [ver](imagenes/mm79.png) · [coordenadas](coordenadas/n79_coordinates.txt) |
| 80 | 17.88408 | sin simetría | ✅ sólido | [ver](imagenes/mm80.png) · [coordenadas](coordenadas/n80_coordinates.txt) |
| 81 | 18.03639 | sin simetría | ✅ sólido | [ver](imagenes/mm81.png) · [coordenadas](coordenadas/n81_coordinates.txt) |
| 82 | 18.21778 | sin simetría | ✅ sólido · mejorado después del envío | [ver](imagenes/mm82.png) · [coordenadas](coordenadas/n82_coordinates.txt) |
| 83 | 18.39207 | sin simetría | ✅ sólido · mejorado después del envío | [ver](imagenes/mm83.png) · [coordenadas](coordenadas/n83_coordinates.txt) |
| 84 | 18.54764 | sin simetría | ✅ sólido · mejorado después del envío | [ver](imagenes/mm84.png) · [coordenadas](coordenadas/n84_coordinates.txt) |
| 85 | 18.72654 | sin simetría | ✅ sólido | [ver](imagenes/mm85.png) · [coordenadas](coordenadas/n85_coordinates.txt) |
| 86 | 18.89656 | sin simetría | ✅ sólido · mejorado después del envío | [ver](imagenes/mm86.png) · [coordenadas](coordenadas/n86_coordinates.txt) |
| 87 | 19.08099 | sin simetría | ✅ sólido · mejorado después del envío | [ver](imagenes/mm87.png) · [coordenadas](coordenadas/n87_coordinates.txt) |
| 88 | 19.22281 | sin simetría | ⚠️ podría mejorarse · mejorado después del envío | [ver](imagenes/mm88.png) · [coordenadas](coordenadas/n88_coordinates.txt) |
| 89 | 19.39498 | sin simetría | ⚠️ podría mejorarse · mejorado después del envío | [ver](imagenes/mm89.png) · [coordenadas](coordenadas/n89_coordinates.txt) |
| 90 | 19.55330 | sin simetría | ✅ sólido · mejorado después del envío | [ver](imagenes/mm90.png) · [coordenadas](coordenadas/n90_coordinates.txt) |
