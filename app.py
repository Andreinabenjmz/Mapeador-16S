"""
app.py — Mapeador de cobertura del gen 16S rRNA (Streamlit).

Ejecutar:
    pip install -r requirements.txt
    streamlit run app.py
"""

import io

import pandas as pd
import streamlit as st

from mapper import (
    V_REGIONS,
    analyze_sequences,
    build_coverage_figure,
    build_overlap_heatmap,
    common_region,
    fetch_reference_fasta,
    insufficient_pairs,
    maximal_comparable_sets,
    parse_fasta,
    CAT_PRINCIPAL,
    CAT_ACEPTABLE,
    CAT_SUPLEMENTARIO,
    CAT_RESECUENCIAR,
)

st.set_page_config(
    page_title="Mapeador 16S rRNA",
    page_icon="🧬",
    layout="wide",
)

st.title("🧬 Mapeador de cobertura del gen 16S rRNA")
st.markdown(
    "Mapea tus secuencias contra un 16S de referencia, muestra qué regiones "
    "variables (V1–V9) cubre cada una y te recomienda si incluirlas en el "
    "árbol principal, en uno suplementario, o re-secuenciarlas."
)

# ---------------------------------------------------------------- sidebar
with st.sidebar:
    st.header("1. Referencia 16S")
    ref_mode = st.radio(
        "Fuente de la referencia",
        ["Descargar de NCBI (accesión)", "Subir archivo FASTA", "Pegar FASTA"],
    )
    ref_seq, ref_name = None, None

    if ref_mode == "Descargar de NCBI (accesión)":
        acc = st.text_input(
            "Número de acceso",
            value="PQ443934.1",
            help="Por defecto: Vibrio alginolyticus NBRC 15630 (cepa tipo). "
                 "También puedes usar E. coli K-12, p. ej. la región rrs.",
        )
        if st.button("Descargar referencia"):
            try:
                fasta = fetch_reference_fasta(acc)
                recs = parse_fasta(fasta)
                if recs:
                    st.session_state["ref"] = recs[0]
                    st.success(f"Descargada: {recs[0][0][:60]}… "
                               f"({len(recs[0][1])} pb)")
                else:
                    st.error("El registro no contiene una secuencia FASTA válida.")
            except Exception as e:
                st.error(f"Error al descargar: {e}")
    elif ref_mode == "Subir archivo FASTA":
        up = st.file_uploader("Archivo FASTA de referencia", type=["fasta", "fa", "fna", "txt"])
        if up is not None:
            recs = parse_fasta(up.getvalue().decode("utf-8", errors="replace"))
            if recs:
                st.session_state["ref"] = recs[0]
                st.success(f"Cargada: {recs[0][0][:60]}… ({len(recs[0][1])} pb)")
    else:
        txt = st.text_area("Pega la secuencia FASTA de referencia", height=140)
        if txt.strip():
            recs = parse_fasta(txt)
            if recs:
                st.session_state["ref"] = recs[0]
                st.success(f"Cargada: {recs[0][0][:60]}… ({len(recs[0][1])} pb)")

    if "ref" in st.session_state:
        ref_name, ref_seq = st.session_state["ref"]

    st.divider()
    st.header("2. Umbrales de decisión")
    thr_main = st.number_input(
        "Longitud mínima para árbol principal (pb)",
        min_value=500, max_value=1600, value=1300, step=10,
    )
    thr_ok = st.number_input(
        "Longitud mínima 'aceptable' (pb)",
        min_value=400, max_value=1600, value=1000, step=10,
    )
    min_v = st.number_input(
        "Regiones V mínimas para árbol suplementario",
        min_value=1, max_value=9, value=3, step=1,
    )

    with st.expander("Regiones variables usadas (numeración E. coli)"):
        st.table(pd.DataFrame(
            [(k, v[0], v[1]) for k, v in V_REGIONS.items()],
            columns=["Región", "Inicio", "Fin"],
        ))

# ---------------------------------------------------------------- entrada
st.header("3. Tus secuencias")
col1, col2 = st.columns(2)
with col1:
    up_q = st.file_uploader(
        "Sube un multi-FASTA con tus secuencias",
        type=["fasta", "fa", "fna", "txt"],
    )
with col2:
    txt_q = st.text_area("…o pégalas aquí en formato FASTA", height=150)

query_text = None
if up_q is not None:
    query_text = up_q.getvalue().decode("utf-8", errors="replace")
elif txt_q.strip():
    query_text = txt_q

if ref_seq is None:
    st.info("Carga primero la secuencia de referencia en la barra lateral "
            "(por defecto se sugiere *V. alginolyticus* NBRC 15630ᵀ).")
    st.stop()
if not query_text:
    st.info("Sube o pega tus secuencias para comenzar el análisis.")
    st.stop()

records = parse_fasta(query_text)
if not records:
    st.error("No se encontraron secuencias válidas en el FASTA proporcionado.")
    st.stop()

st.success(f"{len(records)} secuencias cargadas · Referencia: "
           f"{ref_name[:60]} ({len(ref_seq)} pb)")

# ---------------------------------------------------------------- análisis
results = analyze_sequences(ref_seq, records, thr_main, thr_ok, min_v)
df = pd.DataFrame(results)

st.header("4. Resultados numéricos")


def highlight(row):
    colors = {
        CAT_PRINCIPAL: "background-color: #E8F5E9",
        CAT_ACEPTABLE: "background-color: #FFF8E1",
        CAT_SUPLEMENTARIO: "background-color: #FFF3E0",
        CAT_RESECUENCIAR: "background-color: #FFEBEE",
    }
    return [colors.get(row["Recomendación"], "")] * len(row)


st.dataframe(
    df.drop(columns=["_start", "_end"]).style.apply(highlight, axis=1),
    use_container_width=True,
    hide_index=True,
)

# Advertencia de identidad baja
low_id = df[df["Identidad (%)"] < 90]
if not low_id.empty:
    st.warning(
        "⚠️ Identidad < 90 % contra la referencia en: "
        + ", ".join(low_id["Secuencia"])
        + ". Verifica que sean realmente 16S rRNA del organismo esperado "
          "(posible contaminación o error de lectura)."
    )

# Resumen por categoría
st.subheader("Resumen")
counts = df["Recomendación"].value_counts()
c1, c2, c3, c4 = st.columns(4)
c1.metric(CAT_PRINCIPAL, int(counts.get(CAT_PRINCIPAL, 0)))
c2.metric(CAT_ACEPTABLE, int(counts.get(CAT_ACEPTABLE, 0)))
c3.metric(CAT_SUPLEMENTARIO, int(counts.get(CAT_SUPLEMENTARIO, 0)))
c4.metric(CAT_RESECUENCIAR, int(counts.get(CAT_RESECUENCIAR, 0)))

# Región común
common = common_region(results)
st.subheader("Región común estimada (tras trimming)")
if common and common["length"] > 0:
    st.markdown(
        f"Con las **{common['n']} secuencias del árbol principal**, la región "
        f"común a todas es la posición **{common['start']}–{common['end']}** "
        f"de la referencia: **~{common['length']} pb útiles** para el "
        f"alineamiento final."
    )
    if common["length"] < 1000:
        st.warning("La región común es corta para el clado Harveyi "
                   "(< 1000 pb). Considera re-secuenciar las secuencias más "
                   "cortas para no perder resolución.")
else:
    st.error("Las secuencias seleccionadas no comparten una región común. "
             "Revisa las coordenadas en la tabla.")

# ---------------------------------------------------------------- figura
st.header("5. Mapa gráfico de cobertura")
fig = build_coverage_figure(results, len(ref_seq), ref_name.split()[0])
st.pyplot(fig)

buf = io.BytesIO()
fig.savefig(buf, format="png", dpi=300, bbox_inches="tight")
st.download_button(
    "⬇️ Descargar figura (PNG, 300 dpi)",
    data=buf.getvalue(),
    file_name="cobertura_16S.png",
    mime="image/png",
)

# ------------------------------------------------- matriz de solapamiento
st.header("6. Matriz de solapamiento por pares")
st.markdown(
    "En un árbol filogenético, dos secuencias solo se comparan en las "
    "posiciones que **comparten** sobre la referencia. Esta matriz muestra "
    "cuántos pb se solapan entre cada par de secuencias."
)
min_ov = st.slider(
    "Solapamiento mínimo aceptable por par (pb)",
    min_value=0, max_value=600, value=200, step=10,
    help="Por debajo de este umbral, la comparación entre dos secuencias "
         "se considera poco robusta para un mismo árbol.",
)

fig2 = build_overlap_heatmap(results, min_ov)
st.pyplot(fig2)

buf2 = io.BytesIO()
fig2.savefig(buf2, format="png", dpi=300, bbox_inches="tight")
st.download_button(
    "⬇️ Descargar matriz (PNG, 300 dpi)",
    data=buf2.getvalue(),
    file_name="matriz_solapamiento_16S.png",
    mime="image/png",
)

# Pares problemáticos
bad = insufficient_pairs(results, min_ov)
st.subheader("Pares con solapamiento insuficiente")
if bad:
    st.error(
        f"⚠️ {len(bad)} par(es) de secuencias comparten menos de "
        f"{min_ov} pb. Estas secuencias **no deberían estar juntas en el "
        f"mismo árbol** sin declarar la limitación:"
    )
    st.dataframe(
        pd.DataFrame(bad, columns=["Secuencia A", "Secuencia B",
                                   "Solapamiento (pb)"]),
        use_container_width=True,
        hide_index=True,
    )
else:
    st.success(f"Todas las parejas de secuencias comparten ≥ {min_ov} pb. "
               "Cualquier subconjunto es comparable en un mismo árbol.")

# Conjuntos máximos comparables
st.subheader("Conjuntos máximos comparables")
st.markdown(
    "Grupos de secuencias donde **todos los pares** se solapan al menos "
    f"{min_ov} pb. Cada conjunto es una composición viable para un árbol "
    "(principal o suplementario) sin pares problemáticos."
)
sets = maximal_comparable_sets(results, min_ov)
shown = 0
for s in sets:
    if shown >= 5:
        break
    # Mostrar solo los conjuntos de tamaño relevante
    if len(s) < max(3, len(sets[0]) - 1):
        continue
    with st.expander(f"Conjunto de {len(s)} secuencias", expanded=(shown == 0)):
        st.write(", ".join(s))
    shown += 1

# ---------------------------------------------------------------- exportar
st.header("7. Exportar resultados")
csv = df.drop(columns=["_start", "_end"]).to_csv(index=False).encode("utf-8")
st.download_button(
    "⬇️ Descargar tabla (CSV)",
    data=csv,
    file_name="mapeo_16S_resultados.csv",
    mime="text/csv",
)

# ---------------------------------------------------------------- notas
with st.expander("ℹ️ Cómo interpretar los resultados"):
    st.markdown(
        """
**Qué hace la herramienta.** Alinea cada secuencia contra el 16S de
referencia (alineamiento local Smith–Waterman) y extrae las coordenadas de
inicio y fin sobre la referencia. Con esas coordenadas determina qué
regiones variables (V1–V9, numeración de *E. coli*) cubre cada secuencia.

**Criterios de recomendación** (ajustables en la barra lateral):

- **Árbol principal** (verde): longitud ≥ umbral principal. Cobertura casi
  completa del 16S; máxima resolución.
- **Principal, verificar cobertura** (amarillo): longitud intermedia.
  Revisa que cubra al menos V3–V4 antes de incluirla.
- **Solo árbol suplementario** (naranja): corta, pero cubre ≥3 regiones
  variables. Útil en un árbol exploratorio con el alineamiento recortado a
  la región común, declarado como limitación en el manuscrito.
- **Re-secuenciar** (rojo): corta y con pocas regiones variables. Aporta
  muy poca información filogenética; prioriza re-secuenciar ese aislado.

**Región común.** Es la intersección de todas las secuencias incluidas:
aproxima la longitud útil del alineamiento tras el trimming. Para el clado
Harveyi (donde el 16S ya tiene baja resolución) conviene mantenerla
≥ 1000 pb.

**Matriz de solapamiento.** Muestra, para cada par de secuencias, cuántos
pb comparten sobre la referencia. En un árbol filogenético, dos secuencias
solo se comparan en las posiciones solapadas: un par en rojo (< umbral)
significa que esas dos secuencias no deberían evaluarse juntas sin declarar
la limitación. Los **conjuntos máximos comparables** son las composiciones
de árbol donde ningún par queda en rojo.

**Nota.** Las coordenadas de regiones V están estandarizadas sobre
*E. coli* K-12. En *Vibrio* el 16S tiene longitud casi idéntica
(~1540 pb), así que el desfase es mínimo, pero tómalo como aproximación.
"""
    )
