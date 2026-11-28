"""
mapper.py — Lógica de mapeo de secuencias de 16S rRNA contra una referencia.

Funciones puras (sin dependencia de Streamlit) para:
- Parsear archivos FASTA.
- Alinear cada secuencia contra el 16S de referencia (alineamiento local).
- Extraer coordenadas (inicio/fin) en la referencia.
- Determinar qué regiones variables (V1–V9) cubre cada secuencia.
- Clasificar cada secuencia según su utilidad para el árbol filogenético.
- Calcular la región común (intersección) para estimar el largo del
  alineamiento tras el recorte (trimming).
"""

from Bio.Align import PairwiseAligner

# Regiones variables del 16S rRNA, numeración de E. coli K-12
# (coordenadas aproximadas estándar; válidas también para Vibrio,
# cuyo 16S tiene longitud y estructura muy similares)
V_REGIONS = {
    "V1": (69, 99),
    "V2": (131, 209),
    "V3": (435, 497),
    "V4": (576, 682),
    "V5": (822, 879),
    "V6": (987, 1043),
    "V7": (1117, 1173),
    "V8": (1243, 1294),
    "V9": (1430, 1467),
}

# Categorías de recomendación
CAT_PRINCIPAL = "Árbol principal"
CAT_ACEPTABLE = "Principal (verificar cobertura)"
CAT_SUPLEMENTARIO = "Solo árbol suplementario"
CAT_RESECUENCIAR = "Re-secuenciar"


def parse_fasta(text):
    """Parsea texto FASTA. Devuelve lista de tuplas (nombre, secuencia)."""
    records = []
    name, seq_lines = None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(seq_lines)))
            name = line[1:].strip() or f"secuencia_{len(records) + 1}"
            seq_lines = []
        else:
            seq_lines.append(line)
    if name is not None:
        records.append((name, "".join(seq_lines)))
    # Limpiar: solo caracteres de ADN válidos, mayúsculas
    cleaned = []
    for n, s in records:
        s = "".join(c for c in s.upper() if c in "ACGTUN")
        if s:
            cleaned.append((n, s))
    return cleaned


def make_aligner():
    """Alineador local (Smith-Waterman) con scoring estándar para 16S."""
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1
    return aligner


def map_to_reference(ref_seq, query_seq, aligner=None):
    """
    Alinea query contra ref y devuelve dict con:
    start, end (1-based, en la referencia), identity (%), aligned_len.
    """
    if aligner is None:
        aligner = make_aligner()
    aln = aligner.align(ref_seq, query_seq)[0]
    t_blocks, q_blocks = aln.aligned
    ref_start = t_blocks[0][0] + 1
    ref_end = t_blocks[-1][1]
    matches, aligned_len = 0, 0
    for (ts, te), (qs, qe) in zip(t_blocks, q_blocks):
        seg_t, seg_q = ref_seq[ts:te], query_seq[qs:qe]
        aligned_len += len(seg_t)
        matches += sum(a == b for a, b in zip(seg_t, seg_q))
    identity = (matches / aligned_len * 100) if aligned_len else 0.0
    return {
        "start": ref_start,
        "end": ref_end,
        "identity": identity,
        "aligned_len": aligned_len,
    }


def v_regions_covered(start, end):
    """Regiones variables intersectadas por el intervalo [start, end]."""
    covered = []
    for vname, (vs, ve) in V_REGIONS.items():
        # Intersección real (no solo rozar el borde): al menos 10 pb dentro
        overlap = min(end, ve) - max(start, vs) + 1
        if overlap >= 10:
            covered.append(vname)
    return covered


def classify(length, n_v_regions, thr_main=1300, thr_ok=1000, min_v=3):
    """
    Regla de recomendación:
    - length >= thr_main            -> Árbol principal
    - thr_ok <= length < thr_main   -> Principal (verificar cobertura)
    - length < thr_ok y >= min_v regiones V -> Solo árbol suplementario
    - length < thr_ok y < min_v regiones V  -> Re-secuenciar
    """
    if length >= thr_main:
        return CAT_PRINCIPAL
    if length >= thr_ok:
        return CAT_ACEPTABLE
    if n_v_regions >= min_v:
        return CAT_SUPLEMENTARIO
    return CAT_RESECUENCIAR


def analyze_sequences(ref_seq, records, thr_main=1300, thr_ok=1000, min_v=3):
    """Procesa todas las secuencias. Devuelve lista de dicts con resultados."""
    aligner = make_aligner()
    results = []
    for name, seq in records:
        m = map_to_reference(ref_seq, seq, aligner)
        v_cov = v_regions_covered(m["start"], m["end"])
        cat = classify(len(seq), len(v_cov), thr_main, thr_ok, min_v)
        results.append({
            "Secuencia": name,
            "Longitud (pb)": len(seq),
            "Inicio en ref.": m["start"],
            "Fin en ref.": m["end"],
            "Identidad (%)": round(m["identity"], 2),
            "Regiones V": ", ".join(v_cov) if v_cov else "—",
            "Nº regiones V": len(v_cov),
            "Recomendación": cat,
            "_start": m["start"],
            "_end": m["end"],
        })
    return results


def common_region(results, categories=(CAT_PRINCIPAL, CAT_ACEPTABLE)):
    """
    Intersección de los intervalos mapeados de las secuencias incluidas.
    Estima la longitud útil del alineamiento tras el trimming.
    """
    selected = [r for r in results if r["Recomendación"] in categories]
    if not selected:
        return None
    cstart = max(r["_start"] for r in selected)
    cend = min(r["_end"] for r in selected)
    if cend <= cstart:
        return {"start": cstart, "end": cend, "length": 0, "n": len(selected)}
    return {"start": cstart, "end": cend, "length": cend - cstart + 1,
            "n": len(selected)}


def fetch_reference_fasta(accession, timeout=30):
    """Descarga un registro FASTA desde NCBI (efetch) por número de acceso."""
    import urllib.request
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
           f"?db=nuccore&id={accession}&rettype=fasta&retmode=text")
    return urllib.request.urlopen(url, timeout=timeout).read().decode()


def build_coverage_figure(results, ref_len, ref_name="Referencia 16S"):
    """
    Figura de cobertura: regiones V sombreadas, barra por secuencia
    coloreada según recomendación, y la referencia como barra completa.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    colors = {
        CAT_PRINCIPAL: "#2E7D32",
        CAT_ACEPTABLE: "#F9A825",
        CAT_SUPLEMENTARIO: "#EF6C00",
        CAT_RESECUENCIAR: "#C62828",
    }

    # Ordenar: referencia abajo, luego secuencias de mayor a menor longitud
    rows = sorted(results, key=lambda r: -r["Longitud (pb)"])
    n = len(rows)
    fig_h = max(4.5, 0.42 * (n + 1) + 2.2)
    fig, ax = plt.subplots(figsize=(11, fig_h))

    # Sombrear regiones variables (etiquetas arriba; el eje Y se invierte)
    for vname, (vs, ve) in V_REGIONS.items():
        ax.axvspan(vs, ve, color="#9E9E9E", alpha=0.18, zorder=0)
        ax.text((vs + ve) / 2, -0.95, vname, ha="center", va="bottom",
                fontsize=8, color="#424242")

    # Barra de la referencia (fila 0)
    ax.barh(0, ref_len, left=1, height=0.62, color="#1565C0", zorder=2)
    ax.text(ref_len + 12, 0, ref_name, va="center", fontsize=8,
            color="#1565C0")

    # Barras de secuencias
    yticks, ylabels = [0], [f"{ref_name} ({ref_len} pb)"]
    for i, r in enumerate(rows, start=1):
        ax.barh(i, r["_end"] - r["_start"] + 1, left=r["_start"],
                height=0.62, color=colors[r["Recomendación"]], zorder=2)
        yticks.append(i)
        ylabels.append(f"{r['Secuencia']} ({r['Longitud (pb)']} pb)")

    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=7.5)
    ax.set_xlim(0, max(ref_len, 1550) * 1.08)
    # Eje Y invertido vía set_ylim: referencia arriba, etiquetas V en el tope
    ax.set_ylim(n + 1.2, -1.4)
    ax.set_xlabel("Posición en el gen 16S rRNA (numeración de referencia)")
    ax.set_title("Cobertura de las secuencias sobre el 16S rRNA de referencia")
    ax.grid(axis="x", linestyle=":", alpha=0.4)

    legend = [Patch(facecolor=c, label=lbl) for lbl, c in colors.items()]
    ax.legend(handles=legend, loc="lower right", fontsize=8,
              framealpha=0.95, title="Recomendación", title_fontsize=8)
    fig.tight_layout()
    return fig
