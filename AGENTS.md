# Instrucciones del proyecto

- La aplicación debe abrirse mediante un enlace web, sin instalar programas. Mantener el flujo completamente estático con HTML, JavaScript y WebAssembly.
- El usuario autoriza guardar y publicar los cambios terminados y probados en GitHub sin confirmación adicional. No forzar pushes ni sobrescribir trabajo ajeno.
- Probar el flujo real en navegador y la lectura de los STEP exportados. No describir pruebas del antiguo backend como validación de la conversión WebAssembly.
- Mantener la interfaz en español y un uso simple.
- No presentar STEP facetado como reconstrucción paramétrica ni prometer perfección para STL arbitrarios.
- Utilizar el checkout existente; no crear worktrees salvo petición explícita.
- Antes de instalar cualquier skill, pasarla por skillspector y revisar el resultado. Si skillspector no está disponible o señala problemas, no instalarla y avisar al usuario.
- La interfaz es la del Visor R21 (rama perfeccion_Visualizador_R21 de Conversor_3D): no cambiar su diseño. Solo se conecta al motor de este repositorio. Sin modo de impresión 3D.
- Desde la C17 (y en cada versión siguiente): en `index.html` (etiqueta `<title>` y cabecera `brand-name`, texto y atributo `title`) sustituir «R21 Cloude» por la versión publicada, p. ej. «Visor STL a STEP · C17». Es el único cambio permitido en el diseño R21, pedido por el usuario para no confundir versiones.
