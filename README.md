# Mapeador de cobertura del gen 16S rRNA

Herramienta en Streamlit para decidir qué secuencias de 16S rRNA incluir en un
árbol filogenético, según su posición y cobertura sobre el gen de referencia.

## Qué hace

1. Toma una **referencia 16S** (descargada de NCBI por número de acceso,
   subida como FASTA o pegada como texto). Por defecto sugiere
   *Vibrio alginolyticus* NBRC 15630ᵀ (PQ443934.1).
2. Alinea cada una de tus secuencias contra la referencia (Smith–Waterman)
   y extrae las **coordenadas de inicio y fin** sobre el gen.
3. Determina qué **regiones variables (V1–V9)** cubre cada secuencia
   (numeración de *E. coli* K-12).
4. Clasifica cada secuencia:

   | Categoría | Criterio por defecto |
   |---|---|
   | Árbol principal | ≥ 1300 pb |
   | Principal (verificar cobertura) | 1000–1299 pb |
   | Solo árbol suplementario | < 1000 pb pero ≥ 3 regiones V |
   | Re-secuenciar | < 1000 pb y < 3 regiones V |

   (Los umbrales son ajustables en la barra lateral.)

5. Calcula la **región común** a las secuencias incluidas, que estima la
   longitud útil del alineamiento tras el trimming.

## Resultados que muestra

- **Tabla numérica**: longitud, coordenadas en la referencia, % de identidad,
  regiones V cubiertas y recomendación por secuencia (exportable a CSV).
- **Figura de cobertura**: mapa gráfico con las regiones V sombreadas y una
  barra por secuencia coloreada según recomendación (exportable a PNG 300 dpi).
- **Matriz de solapamiento por pares**: mapa de calor con los pb compartidos
  entre cada par de secuencias sobre la referencia (exportable a PNG). Las
  celdas en rojo marcan pares por debajo del umbral de solapamiento mínimo
  (ajustable) que no deberían compararse en el mismo árbol.
- **Pares con solapamiento insuficiente**: lista explícita de los pares
  problemáticos.
- **Conjuntos máximos comparables**: grupos de secuencias donde todos los
  pares se solapan por encima del umbral; cada conjunto es una composición
  viable para un árbol (principal o suplementario).
- **Advertencia** si alguna secuencia tiene < 90 % de identidad contra la
  referencia (posible contaminación o error de lectura).

## Instalación y ejecución

```bash
pip install -r requirements.txt
streamlit run app.py
```

Se abrirá en el navegador (por defecto en http://localhost:8501).

## Flujo de uso sugerido

1. En la barra lateral, pulsa **Descargar referencia** (usa la accesión por
   defecto o escribe otra, p. ej. la de tu cepa tipo de interés).
2. Sube tu multi-FASTA con los aislados o pégalo en el cuadro de texto.
3. Revisa la tabla y la figura; ajusta umbrales si tu criterio difiere.
4. Exporta el CSV (para el manuscrito/suplementario) y la figura.

## Archivos

- `app.py` — interfaz Streamlit.
- `mapper.py` — lógica de alineamiento, mapeo, clasificación y figura.
- `requirements.txt` — dependencias.

## Notas

- Las coordenadas de las regiones V están estandarizadas sobre *E. coli*
  K-12; en *Vibrio* el 16S tiene longitud casi idéntica (~1540 pb), por lo
  que el desfase es mínimo.
- La herramienta asume secuencias de ADN (A, C, G, T, U, N); otros caracteres
  se eliminan automáticamente.
