"""Streamlit dashboard — Molecular Virology Platform."""

import streamlit as st
import requests
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
from datetime import datetime

API = "http://api:8000/api/v1"

st.set_page_config(
    page_title="Molecular Virology Platform",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

st.markdown("""
<style>
    .block-container { padding-top: 1.5rem; }
    .stMetric { background: #f8f9fa; border: 1px solid #dee2e6; border-radius: 8px; padding: 12px; }
    .stMetric label { color: #495057 !important; }
    .stMetric [data-testid="stMetricValue"] { color: #212529 !important; }
</style>
""", unsafe_allow_html=True)


def api_get(path, params=None):
    try:
        r = requests.get(f"{API}{path}", params=params, timeout=30)
        r.raise_for_status()
        return r.json()
    except Exception as e:
        st.error(f"API error: {e}")
        return None


def api_post(path, json=None):
    try:
        r = requests.post(f"{API}{path}", json=json, timeout=120)
        r.raise_for_status()
        return r.json()
    except Exception as e:
        st.error(f"API error: {e}")
        return None


# ── Sidebar Navigation ───────────────────────────────────────────────
page = st.sidebar.radio(
    "Navigation",
    ["Dashboard", "Collect Data", "Sequence Browser", "Analysis", "Prediction"],
    index=0,
)

st.sidebar.markdown("---")
st.sidebar.markdown("**Molecular Virology Platform** v1.0")
st.sidebar.markdown("Collect · Analyze · Predict")

# ── Dashboard ────────────────────────────────────────────────────────
if page == "Dashboard":
    st.title("Molecular Virology Platform")
    st.markdown("Integrated viral genomics dataset collection, analysis, and prediction.")

    stats = api_get("/stats")
    if stats:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Total Sequences", f"{stats['total_sequences']:,}")
        c2.metric("Virus Families", len(stats["families"]))
        c3.metric("Data Sources", len(stats["sources"]))
        c4.metric("Top Organisms", len(stats["organisms_top"]))

        col1, col2 = st.columns(2)

        with col1:
            if stats["families"]:
                df_fam = pd.DataFrame(list(stats["families"].items()), columns=["Family", "Count"])
                fig = px.pie(df_fam, values="Count", names="Family", title="Sequences by Virus Family",
                             color_discrete_sequence=px.colors.qualitative.Set2)
                fig.update_layout(template="plotly_white", height=400)
                st.plotly_chart(fig, use_container_width=True)

        with col2:
            if stats["organisms_top"]:
                df_org = pd.DataFrame(stats["organisms_top"])
                fig = px.bar(df_org, x="count", y="organism", orientation="h",
                             title="Top Organisms", color="count",
                             color_continuous_scale="Viridis")
                fig.update_layout(template="plotly_white", height=400, yaxis=dict(autorange="reversed"))
                st.plotly_chart(fig, use_container_width=True)

        if stats["sources"]:
            st.subheader("Data Sources")
            df_src = pd.DataFrame(list(stats["sources"].items()), columns=["Source", "Count"])
            st.dataframe(df_src, use_container_width=True)

        if stats.get("date_range"):
            dr = stats["date_range"]
            st.info(f"Collection date range: **{dr['earliest'][:10]}** to **{dr['latest'][:10]}**")
    else:
        st.info("No data yet. Go to **Collect Data** to fetch viral sequences.")


# ── Collect Data ─────────────────────────────────────────────────────
elif page == "Collect Data":
    st.title("Collect Viral Sequence Data")

    tab1, tab2 = st.tabs(["Search Query", "By Virus Family"])

    with tab1:
        st.markdown("Search NCBI GenBank or UniProt for viral sequences.")
        col1, col2 = st.columns([3, 1])
        with col1:
            query = st.text_input("Search query", placeholder="SARS-CoV-2 spike protein")
        with col2:
            source = st.selectbox("Source", ["ncbi", "uniprot"])
        max_results = st.slider("Max results", 10, 500, 50)

        if st.button("Collect", type="primary", key="collect_search"):
            with st.spinner("Fetching from " + source.upper() + "..."):
                result = api_post("/collect", {"query": query, "source": source, "max_results": max_results})
                if result and result.get("data"):
                    d = result["data"]
                    st.success(f"Found: {d.get('found', 0)} | Stored: {d.get('stored', 0)} | Skipped: {d.get('skipped', 0)}")

    with tab2:
        st.markdown("Collect sequences for an entire virus family.")
        families = [
            "Coronaviridae", "Orthomyxoviridae", "Filoviridae",
            "Flaviviridae", "Retroviridae", "Paramyxoviridae",
            "Togaviridae", "Rhabdoviridae",
        ]
        family = st.selectbox("Virus Family", families)
        max_fam = st.slider("Max results", 10, 500, 50, key="fam_slider")

        if st.button("Collect Family", type="primary", key="collect_family"):
            with st.spinner(f"Fetching {family}..."):
                result = api_post("/collect/family", {"family": family, "max_results": max_fam})
                if result and result.get("data"):
                    d = result["data"]
                    st.success(f"Found: {d.get('found', 0)} | Stored: {d.get('stored', 0)} | Skipped: {d.get('skipped', 0)}")


# ── Sequence Browser ─────────────────────────────────────────────────
elif page == "Sequence Browser":
    st.title("Sequence Browser")

    col1, col2, col3 = st.columns(3)
    with col1:
        org_filter = st.text_input("Organism filter", "")
    with col2:
        fam_filter = st.text_input("Family filter", "")
    with col3:
        limit = st.number_input("Limit", 10, 500, 50)

    params = {"limit": limit}
    if org_filter:
        params["organism"] = org_filter
    if fam_filter:
        params["family"] = fam_filter

    seqs = api_get("/sequences", params)
    if seqs:
        df = pd.DataFrame(seqs)
        if not df.empty:
            display_cols = [c for c in ["accession", "organism", "family", "gene", "product",
                                         "host", "country", "sequence_length", "source"] if c in df.columns]
            st.dataframe(df[display_cols], use_container_width=True, height=500)

            selected_id = st.selectbox("Select sequence for detail", df["id"].tolist(),
                                       format_func=lambda x: df[df["id"] == x]["accession"].values[0])
            if st.button("View Detail"):
                detail = api_get(f"/sequences/{selected_id}")
                if detail:
                    st.json(detail)
        else:
            st.info("No sequences found with current filters.")
    else:
        st.info("No sequences in database.")


# ── Analysis ─────────────────────────────────────────────────────────
elif page == "Analysis":
    st.title("Sequence Analysis")

    analysis_type = st.selectbox("Analysis Type", [
        "GC Content", "Codon Usage", "K-mer Frequencies",
        "Mutation Scan", "Phylogenetic Tree", "Sequence Complexity",
    ])

    if analysis_type in ["GC Content", "Codon Usage", "K-mer Frequencies", "Sequence Complexity"]:
        input_method = st.radio("Input", ["From database", "Paste sequence"])
        seq_id, raw_seq = None, None

        if input_method == "From database":
            seqs = api_get("/sequences", {"limit": 100})
            if seqs:
                options = {s["id"]: f"{s['accession']} - {s['organism']}" for s in seqs}
                seq_id = st.selectbox("Select sequence", list(options.keys()), format_func=lambda x: options[x])
        else:
            raw_seq = st.text_area("Paste sequence", height=150, placeholder="ATGCGATCG...")

        if st.button("Run Analysis", type="primary"):
            payload = {}
            if seq_id:
                payload["sequence_id"] = seq_id
            if raw_seq:
                payload["raw_sequence"] = raw_seq

            endpoint_map = {
                "GC Content": "/analysis/gc-content",
                "Codon Usage": "/analysis/codon-usage",
                "Sequence Complexity": "/analysis/complexity",
            }

            if analysis_type == "K-mer Frequencies":
                k = st.session_state.get("k_val", 4)
                params = {"k": k}
                if seq_id:
                    params["sequence_id"] = seq_id
                if raw_seq:
                    params["raw_sequence"] = raw_seq
                result = api_post(f"/analysis/kmer?k={k}", payload)
            else:
                result = api_post(endpoint_map[analysis_type], payload)

            if result and result.get("data"):
                data = result["data"]
                st.json(data)

                if analysis_type == "GC Content" and "gc_profile" in data:
                    profile = pd.DataFrame(data["gc_profile"])
                    fig = px.line(profile, x="position", y="gc_fraction", title="GC Content Profile")
                    fig.update_layout(template="plotly_white")
                    st.plotly_chart(fig, use_container_width=True)

                if analysis_type == "Codon Usage" and "top_codons" in data:
                    df_codons = pd.DataFrame(data["top_codons"])
                    fig = px.bar(df_codons, x="codon", y="count", color="amino_acid",
                                 title="Top Codon Usage")
                    fig.update_layout(template="plotly_white")
                    st.plotly_chart(fig, use_container_width=True)

    elif analysis_type == "Mutation Scan":
        col1, col2 = st.columns(2)
        with col1:
            organism = st.text_input("Organism", "SARS-CoV-2")
        with col2:
            scan_limit = st.slider("Max sequences", 10, 500, 100)

        if st.button("Scan Mutations", type="primary"):
            with st.spinner("Scanning..."):
                result = api_post("/analysis/mutations", {"organism": organism, "limit": scan_limit})
                if result and result.get("data"):
                    data = result["data"]
                    if "error" not in data:
                        st.metric("Total Mutations", data.get("total_mutations_found", 0))
                        st.metric("Ti/Tv Ratio", data.get("transition_transversion_ratio", "N/A"))

                        if data.get("mutation_hotspots"):
                            df_hot = pd.DataFrame(data["mutation_hotspots"])
                            fig = px.bar(df_hot.head(20), x="position", y="total_mutations",
                                         title="Mutation Hotspots")
                            fig.update_layout(template="plotly_white")
                            st.plotly_chart(fig, use_container_width=True)
                    else:
                        st.warning(data["error"])

    elif analysis_type == "Phylogenetic Tree":
        col1, col2 = st.columns(2)
        with col1:
            organism = st.text_input("Organism", "", key="phylo_org")
        with col2:
            family = st.text_input("Family", "", key="phylo_fam")
        tree_limit = st.slider("Max sequences", 3, 100, 30)

        if st.button("Build Tree", type="primary"):
            with st.spinner("Building phylogenetic tree..."):
                payload = {"limit": tree_limit}
                if organism:
                    payload["organism"] = organism
                if family:
                    payload["family"] = family
                result = api_post("/analysis/phylo-tree", payload)
                if result and result.get("data"):
                    data = result["data"]
                    if "error" not in data:
                        st.success(f"Tree built: {data.get('num_leaves', 0)} leaves, {data.get('num_internal_nodes', 0)} internal nodes")
                        if data.get("edges"):
                            df_edges = pd.DataFrame(data["edges"])
                            st.dataframe(df_edges, use_container_width=True)
                    else:
                        st.warning(data["error"])


# ── Prediction ───────────────────────────────────────────────────────
elif page == "Prediction":
    st.title("ML Predictions")

    pred_type = st.selectbox("Prediction Type", [
        "Train Model", "Mutation Hotspots", "Evolution Trajectory", "Drug Resistance",
    ])

    if pred_type == "Train Model":
        st.markdown("Train an ML model on collected sequences.")
        col1, col2 = st.columns(2)
        with col1:
            organism = st.text_input("Organism", "Influenza A virus")
        with col2:
            model_type = st.selectbox("Model", ["hotspot", "resistance"])
        train_limit = st.slider("Training sequences", 10, 500, 100)
        if model_type == "resistance":
            st.caption(
                "Resistance training is disabled: the API does not fabricate labels. "
                "Use **Drug Resistance** for literature-based protein scans."
            )

        if st.button("Train", type="primary"):
            with st.spinner("Training model..."):
                result = api_post("/predict/train", {
                    "organism": organism, "model_type": model_type, "limit": train_limit,
                })
                if result and result.get("data"):
                    data = result["data"]
                    if "error" not in data:
                        st.success("Model trained successfully!")
                        st.json(data)
                    else:
                        st.warning(data.get("error", "Training failed"))
                        if data.get("detail"):
                            st.info(data["detail"])

    elif pred_type == "Mutation Hotspots":
        input_method = st.radio("Input", ["From database", "Paste sequence"], key="hotspot_input")
        seq_id, raw_seq = None, None
        if input_method == "From database":
            seqs = api_get("/sequences", {"limit": 100})
            if seqs:
                options = {s["id"]: f"{s['accession']} - {s['organism']}" for s in seqs}
                seq_id = st.selectbox("Select", list(options.keys()), format_func=lambda x: options[x])
        else:
            raw_seq = st.text_area("Paste sequence", height=150)

        top_n = st.slider("Top N hotspots", 5, 50, 20)
        if st.button("Predict Hotspots", type="primary"):
            payload = {"top_n": top_n}
            if seq_id:
                payload["sequence_id"] = seq_id
            if raw_seq:
                payload["raw_sequence"] = raw_seq
            result = api_post("/predict/hotspots", payload)
            if result and result.get("data"):
                data = result["data"]
                if "error" not in data and data.get("top_hotspots"):
                    df = pd.DataFrame(data["top_hotspots"])
                    fig = px.scatter(df, x="position", y="probability", size="probability",
                                     color="probability", color_continuous_scale="Reds",
                                     title="Predicted Mutation Hotspots")
                    fig.update_layout(template="plotly_white")
                    st.plotly_chart(fig, use_container_width=True)
                    st.dataframe(df, use_container_width=True)
                else:
                    st.warning(data.get("error", "No results"))

    elif pred_type == "Evolution Trajectory":
        organism = st.text_input("Organism", "SARS-CoV-2", key="evo_org")
        steps = st.slider("Future time steps", 1, 20, 5)

        if st.button("Predict Evolution", type="primary"):
            with st.spinner("Predicting..."):
                result = api_post("/predict/evolution", {
                    "organism": organism, "n_future_steps": steps,
                })
                if result and result.get("data"):
                    data = result["data"]
                    if "error" not in data:
                        observed = pd.DataFrame(data["observed"])
                        predicted = pd.DataFrame(data["predictions"])

                        fig = go.Figure()
                        fig.add_trace(go.Scatter(x=observed["days"], y=observed["mutations"],
                                                  mode="markers+lines", name="Observed"))
                        fig.add_trace(go.Scatter(x=predicted["days"], y=predicted["predicted_mutations"],
                                                  mode="markers+lines", name="Predicted",
                                                  line=dict(dash="dash")))
                        fig.update_layout(title="Evolution Trajectory", template="plotly_white",
                                          xaxis_title="Days", yaxis_title="Mutations")
                        st.plotly_chart(fig, use_container_width=True)
                        st.metric("Mutation rate (per day)", data.get("mutation_rate_per_day", "N/A"))
                    else:
                        st.warning(data["error"])

    elif pred_type == "Drug Resistance":
        st.caption(
            "Calls use curated literature positions on **protein** sequences only. "
            "Nucleotide genomes return inconclusive until translated with correct numbering."
        )
        organism = st.text_input("Organism", "Influenza A virus", key="res_org")
        input_method = st.radio("Input", ["From database", "Paste sequence"], key="res_input")
        seq_id, raw_seq = None, None
        if input_method == "From database":
            seqs = api_get("/sequences", {"limit": 100})
            if seqs:
                options = {s["id"]: f"{s['accession']} - {s['organism']}" for s in seqs}
                seq_id = st.selectbox("Select", list(options.keys()), format_func=lambda x: options[x])
        else:
            raw_seq = st.text_area("Paste sequence", height=150, key="res_seq")

        if st.button("Predict Resistance", type="primary"):
            payload = {"organism": organism}
            if seq_id:
                payload["sequence_id"] = seq_id
            if raw_seq:
                payload["raw_sequence"] = raw_seq
            result = api_post("/predict/resistance", payload)
            if result and result.get("data"):
                data = result["data"]
                if "error" not in data:
                    st.metric("Assessment", data.get("prediction", "N/A").replace("_", " ").title())
                    if data.get("summary"):
                        st.write(data["summary"])
                    markers = data.get("markers") or data.get("known_resistance_markers")
                    if markers:
                        st.subheader("Marker scan (sequence-derived)")
                        st.dataframe(pd.DataFrame(markers), use_container_width=True)
                else:
                    st.warning(data["error"])
