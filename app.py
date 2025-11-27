import streamlit as st
import primer3
import gene_fetcher
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.lines import Line2D

def design_primers(sequence, product_size_min=100, product_size_max=300, primer_opt_size=20, primer_min_tm=57.0, primer_max_tm=63.0, target_junction=None):
    """
    Generates primers using primer3-py.
    """
    seq_args = {
        'SEQUENCE_ID': 'example',
        'SEQUENCE_TEMPLATE': sequence,
        'SEQUENCE_INCLUDED_REGION': [0, len(sequence)]
    }
    
    # If a target junction is provided (position in cDNA), we force primers to overlap it.
    if target_junction:
        # Target 20bp around the junction to ensure product spans it
        # Ensure we don't go out of bounds
        start = max(1, target_junction - 10)
        length = 20
        if start + length > len(sequence):
            length = len(sequence) - start
            
        seq_args['SEQUENCE_TARGET'] = [start, length] 

    global_args = {
        'PRIMER_OPT_SIZE': primer_opt_size,
        'PRIMER_PICK_INTERNAL_OLIGO': 1,
        'PRIMER_INTERNAL_MAX_SELF_END': 8,
        'PRIMER_MIN_SIZE': 18,
        'PRIMER_MAX_SIZE': 25,
        'PRIMER_OPT_TM': 60.0,
        'PRIMER_MIN_TM': primer_min_tm,
        'PRIMER_MAX_TM': primer_max_tm,
        'PRIMER_MIN_GC': 20.0,
        'PRIMER_MAX_GC': 80.0,
        'PRIMER_MAX_POLY_X': 100,
        'PRIMER_INTERNAL_MAX_POLY_X': 100,
        'PRIMER_SALT_MONOVALENT': 50.0,
        'PRIMER_DNA_CONC': 50.0,
        'PRIMER_MAX_NS_ACCEPTED': 0,
        'PRIMER_MAX_SELF_ANY': 12,
        'PRIMER_MAX_SELF_END': 8,
        'PRIMER_PAIR_MAX_COMPL_ANY': 12,
        'PRIMER_PAIR_MAX_COMPL_END': 8,
        'PRIMER_PRODUCT_SIZE_RANGE': [[product_size_min, product_size_max]]
    }

    try:
        results = primer3.bindings.designPrimers(seq_args, global_args)
        return results
    except Exception as e:
        return {"error": str(e)}

def plot_gene_structure(exons, transcript_name, highlight_primers=None):
    """
    Plots the gene structure (exons and introns) using matplotlib.
    Uses a "Compact View" where introns are reduced to fixed gaps.
    Plots in cDNA order (5' -> 3').
    highlight_primers: dict with 'fwd_start', 'fwd_len', 'rev_start', 'rev_len' (all in cDNA coordinates)
    """
    fig, ax = plt.subplots(figsize=(12, 4)) # Adjusted height
    
    # Sort exons by genomic start first
    sorted_exons = sorted(exons, key=lambda x: x['start'])
    
    if not sorted_exons:
        return fig
        
    # Check strand to determine 5'->3' order
    strand = sorted_exons[0].get('strand', 1)
    ordered_exons = sorted_exons if strand == 1 else sorted_exons[::-1]
    
    # Visual parameters
    current_x = 0
    intron_gap = 40 # Slightly smaller gap
    exon_visual_map = [] 
    
    current_cdna = 1
    
    # Colors
    exon_color = '#66c2a5' # Soft Green/Teal
    exon_edge = '#333333'
    intron_color = '#b3b3b3' # Light Gray
    
    # Legend Handles
    legend_elements = [
        patches.Patch(facecolor=exon_color, edgecolor=exon_edge, label='Exon'),
        Line2D([0], [0], color=intron_color, lw=1.5, label='Intron'),
    ]
    
    # Iterate and draw in cDNA order
    for i, exon in enumerate(ordered_exons):
        exon_len = exon['end'] - exon['start'] + 1
        
        # Draw Exon (Thinner: height 0.12 instead of 0.2)
        # Centered at y=0.5
        rect = patches.Rectangle((current_x, 0.44), exon_len, 0.12, linewidth=1, edgecolor=exon_edge, facecolor=exon_color, zorder=2)
        ax.add_patch(rect)
        
        # Label Exon (Closer to rectangle)
        ax.text(current_x + exon_len/2, 0.60, f"E{i+1}", ha='center', fontsize=9, fontweight='bold', color='#333333')
        if exon_len > 20: 
            ax.text(current_x + exon_len/2, 0.35, f"{exon_len}bp", ha='center', fontsize=8, color='#555555')
        
        # Store map
        exon_visual_map.append({
            'visual_start': current_x,
            'visual_end': current_x + exon_len,
            'cdna_start': current_cdna,
            'cdna_end': current_cdna + exon_len - 1
        })
        
        current_cdna += exon_len
        
        # Draw Intron (if not last)
        if i < len(ordered_exons) - 1:
            next_start = current_x + exon_len
            next_end = next_start + intron_gap
            
            # Draw Line
            ax.plot([next_start, next_end], [0.5, 0.5], color=intron_color, linestyle='-', linewidth=1.5, zorder=1)
            
            # Label Intron
            if strand == 1:
                actual_intron_len = ordered_exons[i+1]['start'] - exon['end'] - 1
            else:
                actual_intron_len = exon['start'] - ordered_exons[i+1]['end'] - 1
                
            if actual_intron_len > 0:
                label = f"{actual_intron_len}bp"
                if actual_intron_len > 1000:
                    label = f"{actual_intron_len/1000:.1f}kb"
                ax.text(next_start + intron_gap/2, 0.53, label, ha='center', fontsize=7, color='#777777')
            
            current_x = next_end
        else:
            current_x += exon_len

    # Helper to find visual X for a cDNA pos
    def get_visual_x(cdna_pos):
        for item in exon_visual_map:
            if item['cdna_start'] <= cdna_pos <= item['cdna_end']:
                offset = cdna_pos - item['cdna_start']
                return item['visual_start'] + offset
        return None

    # Draw Primers if requested
    if highlight_primers:
        fwd_start = highlight_primers['fwd_start']
        fwd_x = get_visual_x(fwd_start)
        rev_start = highlight_primers['rev_start'] 
        rev_x = get_visual_x(rev_start)
        
        # Primer Colors
        fwd_color = '#fc8d62' # Orange/Red
        rev_color = '#8da0cb' # Blue/Purple
        amp_color = '#e78ac3' # Pink/Purple
        
        if fwd_x is not None:
            # Draw Forward Arrow (Slightly above exons)
            ax.arrow(fwd_x, 0.75, highlight_primers['fwd_len'], 0, head_width=0.04, head_length=10, fc=fwd_color, ec=fwd_color, length_includes_head=True, zorder=3)
            legend_elements.append(Line2D([0], [0], color=fwd_color, lw=2, label='Fwd Primer'))
            
        if rev_x is not None:
            # Draw Reverse Arrow (pointing left)
            ax.arrow(rev_x, 0.75, -highlight_primers['rev_len'], 0, head_width=0.04, head_length=10, fc=rev_color, ec=rev_color, length_includes_head=True, zorder=3)
            legend_elements.append(Line2D([0], [0], color=rev_color, lw=2, label='Rev Primer'))
            
        if fwd_x is not None and rev_x is not None:
            # Draw Amplicon Line (Below exons)
            ax.plot([fwd_x, rev_x], [0.25, 0.25], color=amp_color, linestyle='-', linewidth=2, zorder=1)
            ax.text((fwd_x + rev_x)/2, 0.20, "Amplicon", color=amp_color, ha='center', fontsize=9, fontweight='bold')
            legend_elements.append(Line2D([0], [0], color=amp_color, linestyle='-', lw=2, label='Amplicon'))

    ax.set_ylim(0, 1)
    ax.set_xlim(-50, current_x + 50)
    ax.set_yticks([])
    ax.set_xticks([])
    ax.set_xlabel("Gene Structure (5' -> 3')", fontsize=10, color='#555555')
    ax.set_title(f"Gene Structure: {transcript_name}", fontsize=14, fontweight='bold', pad=15)
    
    # Remove spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    
    # Add Legend
    ax.legend(handles=legend_elements, loc='upper right', fontsize=9, frameon=True, edgecolor='#cccccc')
    
    return fig

st.set_page_config(page_title="Easy Primer Design", page_icon="🧬", layout="wide")

st.title("🧬 Easy Primer Design Tool")

# Sidebar for settings
with st.sidebar:
    st.header("Settings")
    st.markdown("Adjust these if you have specific needs.")
    
    product_size_min = st.number_input("Min Product Size", value=100, step=10)
    product_size_max = st.number_input("Max Product Size", value=300, step=10)
    
    st.markdown("---")
    primer_opt_size = st.slider("Optimal Primer Size", 18, 30, 20)
    
    st.markdown("---")
    tm_range = st.slider("Melting Temperature (Tm) Range", 50.0, 75.0, (57.0, 63.0))

# Tabs
tab1, tab2, tab3, tab4 = st.tabs(["Paste Sequence", "Search by Gene (RT-PCR)", "Cloning Design", "Promoter Design (pGL3)"])

with tab1:
    st.markdown("### Paste Raw Sequence")
    st.markdown("Use this if you already have your DNA sequence.")
    sequence_input_raw = st.text_area("Paste your DNA Sequence here:", height=200, placeholder="ATGC...", key="raw_seq")
    
    if st.button("Generate Primers (Raw)", type="primary"):
        if not sequence_input_raw:
            st.warning("Please enter a DNA sequence first.")
        else:
            clean_seq = "".join(sequence_input_raw.split()).upper()
            if not all(c in "ATGCN" for c in clean_seq):
                 st.error("Invalid characters found. Use A, T, G, C, N.")
            else:
                with st.spinner("Designing primers..."):
                    results = design_primers(clean_seq, product_size_min, product_size_max, primer_opt_size, tm_range[0], tm_range[1])
                
                if "error" in results:
                    st.error(f"Error: {results['error']}")
                elif results.get('PRIMER_PAIR_NUM_RETURNED', 0) == 0:
                    st.warning("No primers found.")
                else:
                    st.success(f"Found {results['PRIMER_PAIR_NUM_RETURNED']} primer pairs!")
                    for i in range(results['PRIMER_PAIR_NUM_RETURNED']):
                        with st.expander(f"Primer Pair {i+1}", expanded=(i==0)):
                            col1, col2 = st.columns(2)
                            
                            # Forward Primer
                            fwd_seq = results[f'PRIMER_LEFT_{i}_SEQUENCE']
                            fwd_tm = results[f'PRIMER_LEFT_{i}_TM']
                            fwd_gc = results[f'PRIMER_LEFT_{i}_GC_PERCENT']
                            
                            with col1:
                                st.markdown("### Forward Primer")
                                st.code(fwd_seq, language="text")
                                st.markdown(f"**Tm:** {fwd_tm:.2f}°C | **GC:** {fwd_gc:.1f}% | **Length:** {len(fwd_seq)} bp")

                            # Reverse Primer
                            rev_seq = results[f'PRIMER_RIGHT_{i}_SEQUENCE']
                            rev_tm = results[f'PRIMER_RIGHT_{i}_TM']
                            rev_gc = results[f'PRIMER_RIGHT_{i}_GC_PERCENT']
                            
                            with col2:
                                st.markdown("### Reverse Primer")
                                st.code(rev_seq, language="text")
                                st.markdown(f"**Tm:** {rev_tm:.2f}°C | **GC:** {rev_gc:.1f}% | **Length:** {len(rev_seq)} bp")
                            
                            st.markdown(f"**Product Size:** {results[f'PRIMER_PAIR_{i}_PRODUCT_SIZE']} bp")

with tab2:
    st.markdown("### Search by Gene Name")
    st.markdown("Enter a gene symbol (e.g., **BRCA1**, **TP53**, **GAPDH**) to fetch transcripts and design exon-spanning primers.")
    
    # Use a form to allow "Enter" key to submit
    with st.form(key='gene_search_form'):
        col_search, col_btn = st.columns([3, 1])
        with col_search:
            gene_name = st.text_input("Gene Symbol", placeholder="e.g. TP53")
        with col_btn:
            search_clicked = st.form_submit_button("Search Gene")
        
    if search_clicked and gene_name:
        with st.spinner(f"Searching for {gene_name}..."):
            gene_id = gene_fetcher.get_gene_id(gene_name)
            if not gene_id:
                st.error(f"Gene '{gene_name}' not found.")
            else:
                st.session_state['gene_id'] = gene_id
                st.session_state['transcripts'] = gene_fetcher.get_transcripts(gene_id)
                st.success(f"Found Gene ID: {gene_id}")
                
    if 'transcripts' in st.session_state:
        transcripts = st.session_state['transcripts']
        
        # Create DataFrame for display
        df = pd.DataFrame(transcripts)
        # Select relevant columns and rename for clarity
        display_df = df[['id', 'name', 'biotype', 'length', 'cds_length', 'is_canonical']].copy()
        display_df.columns = ['Transcript ID', 'Name', 'Biotype', 'cDNA Length (bp)', 'CDS Length (bp)', 'Canonical?']
        # Add a visual indicator for Canonical
        display_df['Canonical?'] = display_df['Canonical?'].apply(lambda x: "✅ Yes" if x else "")
        
        st.markdown("#### Available Transcripts")
        st.dataframe(display_df, use_container_width=True, hide_index=True)
        
        st.markdown("#### Select Transcript to Design Primers")
        # Transcript Selection
        transcript_options = {f"{t['name']} ({t['id']}) - {t['biotype']}": t for t in transcripts}
        selected_label = st.selectbox("Select Transcript", options=list(transcript_options.keys()))
        selected_transcript = transcript_options[selected_label]
        
        # Show Exon Schematic and Table immediately upon selection
        if selected_transcript.get('exons'):
            st.markdown("#### Gene Structure (Exon Map)")
            
            # Check for visualization request
            highlight_data = None
            if 'viz_primer' in st.session_state:
                p = st.session_state['viz_primer']
                # Convert to cDNA coordinates (1-indexed)
                # Primer3 is 0-indexed.
                
                utr5_len = 0
                if st.session_state.get('seq_type') == 'cds':
                    utr5_len = selected_transcript.get('utr5_length', 0)
                
                highlight_data = {
                    'fwd_start': p['fwd_start'] + utr5_len + 1,
                    'fwd_len': p['fwd_len'],
                    'rev_start': p['rev_start'] + utr5_len + 1,
                    'rev_len': p['rev_len']
                }
            
            fig = plot_gene_structure(selected_transcript['exons'], selected_transcript['name'], highlight_primers=highlight_data)
            st.pyplot(fig)
            
            # Download Button
            import io
            buf = io.BytesIO()
            fig.savefig(buf, format="png", bbox_inches='tight', dpi=300)
            buf.seek(0)
            
            st.download_button(
                label="Download Image 📷",
                data=buf,
                file_name=f"gene_structure_{selected_transcript['name']}.png",
                mime="image/png"
            )
            
            st.markdown("#### Exon Details")
            # Prepare Exon Table with cDNA coordinates
            detailed_exons = gene_fetcher.get_exon_details(selected_transcript)
            
            exons_data = []
            for exon in detailed_exons:
                exons_data.append({
                    "Exon Number": exon['exon_number'],
                    "Length (bp)": exon['length'],
                    "cDNA Start": exon['cdna_start'],
                    "cDNA End": exon['cdna_end']
                })
            st.dataframe(pd.DataFrame(exons_data), use_container_width=True, hide_index=True)
        
        st.markdown("#### Sequence Selection")
        seq_type = st.radio("Choose Sequence Type:", ["Full cDNA (mRNA)", "Coding Sequence (CDS)"])
        
        if st.button("Fetch Sequence"):
            with st.spinner("Fetching sequence..."):
                type_param = 'cds' if "Coding" in seq_type else 'cdna'
                seq = gene_fetcher.get_sequence(selected_transcript['id'], type_param)
                junctions = gene_fetcher.get_exon_junctions(selected_transcript)
                
                st.session_state['current_seq'] = seq
                st.session_state['junctions'] = junctions
                st.session_state['seq_type'] = type_param
                # Reset visualization when new sequence is fetched
                if 'viz_primer' in st.session_state:
                    del st.session_state['viz_primer']
                
        if 'current_seq' in st.session_state:
            seq = st.session_state['current_seq']
            junctions = st.session_state['junctions']
            current_type = st.session_state.get('seq_type', 'cdna')
            
            st.markdown(f"**Sequence ({current_type.upper()})**")
            st.code(seq, language="text") # Has copy button
            
            target_pos = None
            
            # Prepare Junction Options based on Sequence Type
            junction_options = {}
            
            if current_type == 'cdna':
                # Use cDNA positions directly
                junction_options = {f"Exon {j['exon_number']} - {j['next_exon']} (Pos: {j['cdna_position']})": j['cdna_position'] for j in junctions}
            else:
                # CDS Mode: Map cDNA positions to CDS positions
                # CDS_Pos = cDNA_Pos - UTR5_Len
                utr5_len = selected_transcript.get('utr5_length', 0)
                cds_len = selected_transcript.get('cds_length', 0)
                
                for j in junctions:
                    cds_pos = j['cdna_position'] - utr5_len
                    # Filter: Must be inside CDS ( > 0 and < cds_len)
                    if 0 < cds_pos < cds_len:
                        junction_options[f"Exon {j['exon_number']} - {j['next_exon']} (CDS Pos: {cds_pos})"] = cds_pos
            
            junction_options["None (Anywhere)"] = None
            
            if not junction_options:
                 st.info("No exon junctions found within the Coding Sequence.")
            
            selected_junction_label = st.selectbox("Target Exon Junction", options=list(junction_options.keys()))
            target_pos = junction_options[selected_junction_label]
            
            if st.button("Generate Primers (Gene)", type="primary"):
                with st.spinner("Designing primers..."):
                    results = design_primers(
                        seq, 
                        product_size_min, 
                        product_size_max, 
                        primer_opt_size, 
                        tm_range[0], 
                        tm_range[1],
                        target_junction=target_pos
                    )
                
                if "error" in results:
                    st.error(f"Error: {results['error']}")
                elif results.get('PRIMER_PAIR_NUM_RETURNED', 0) == 0:
                    st.warning("No primers found. Try changing settings.")
                else:
                    st.success(f"Found {results['PRIMER_PAIR_NUM_RETURNED']} primer pairs!")
                    
                    # Store results in session state to persist across visualization clicks
                    st.session_state['primer_results'] = results
            
            # Display Results from Session State
            if 'primer_results' in st.session_state:
                results = st.session_state['primer_results']
                
                for i in range(results['PRIMER_PAIR_NUM_RETURNED']):
                    with st.expander(f"Primer Pair {i+1}", expanded=(i==0)):
                        col1, col2, col3 = st.columns([2, 2, 1])
                        
                        # Forward Primer
                        fwd_seq = results[f'PRIMER_LEFT_{i}_SEQUENCE']
                        fwd_tm = results[f'PRIMER_LEFT_{i}_TM']
                        fwd_gc = results[f'PRIMER_LEFT_{i}_GC_PERCENT']
                        fwd_start = results[f'PRIMER_LEFT_{i}'][0]
                        fwd_len = results[f'PRIMER_LEFT_{i}'][1]
                        
                        with col1:
                            st.markdown("### Forward Primer")
                            st.code(fwd_seq, language="text")
                            st.markdown(f"**Tm:** {fwd_tm:.2f}°C | **GC:** {fwd_gc:.1f}% | **Length:** {len(fwd_seq)} bp")

                        # Reverse Primer
                        rev_seq = results[f'PRIMER_RIGHT_{i}_SEQUENCE']
                        rev_tm = results[f'PRIMER_RIGHT_{i}_TM']
                        rev_gc = results[f'PRIMER_RIGHT_{i}_GC_PERCENT']
                        rev_start = results[f'PRIMER_RIGHT_{i}'][0]
                        rev_len = results[f'PRIMER_RIGHT_{i}'][1]
                        
                        with col2:
                            st.markdown("### Reverse Primer")
                            st.code(rev_seq, language="text")
                            st.markdown(f"**Tm:** {rev_tm:.2f}°C | **GC:** {rev_gc:.1f}% | **Length:** {len(rev_seq)} bp")
                        
                        with col3:
                            st.markdown(f"**Product Size:** {results[f'PRIMER_PAIR_{i}_PRODUCT_SIZE']} bp")
                            
                            # Visualization Button
                            if st.button("Visualize on Graph", key=f"viz_{i}"):
                                st.session_state['viz_primer'] = {
                                    'fwd_start': fwd_start,
                                    'fwd_len': fwd_len,
                                    'rev_start': rev_start,
                                    'rev_len': rev_len
                                }
                                st.rerun()
                                
                            # Specificity Check Button
                            if st.button("Check Specificity (BLAST)", key=f"blast_{i}"):
                                with st.spinner("Running BLAST against Human RefSeq RNA... This may take ~30-60 seconds."):
                                    import specificity_checker
                                    hits = specificity_checker.check_specificity(fwd_seq, rev_seq)
                                    
                                    if "error" in hits:
                                        st.error(f"BLAST Error: {hits['error']}")
                                    else:
                                        # Analyze hits
                                        # We expect hits for the target gene.
                                        # We want to warn if there are hits for OTHER genes.
                                        
                                        target_gene = selected_transcript['name']
                                        off_targets = []
                                        target_found = False
                                        
                                        for hit in hits:
                                            gene = hit.get('gene', 'Unknown')
                                            if gene == target_gene or gene in target_gene: # Simple string match
                                                target_found = True
                                            else:
                                                off_targets.append(gene)
                                        
                                        # Remove duplicates
                                        off_targets = list(set(off_targets))
                                        
                                        if not off_targets:
                                            st.success(f"✅ Specific! Matches target gene '{target_gene}' only.")
                                        else:
                                            st.warning(f"⚠️ Potential Off-Target Hits found in: {', '.join(off_targets)}")
                                            with st.expander("View BLAST Details"):
                                                st.write(hits)


with tab3:
    st.markdown("### Cloning Primer Design")
    st.markdown("Design primers with **Restriction Sites** for cloning into a plasmid.")
    
    # 1. Gene Search (Reuse logic or new state?)
    # Let's use a separate state for cloning to avoid confusion
    with st.form(key='cloning_search_form'):
        col_c_search, col_c_btn = st.columns([3, 1])
        with col_c_search:
            c_gene_name = st.text_input("Gene Symbol", placeholder="e.g. GFP, INS")
        with col_c_btn:
            c_search_clicked = st.form_submit_button("Search Gene (CDS)")
            
    if c_search_clicked and c_gene_name:
        with st.spinner(f"Searching for {c_gene_name}..."):
            c_gene_id = gene_fetcher.get_gene_id(c_gene_name)
            if not c_gene_id:
                st.error(f"Gene '{c_gene_name}' not found.")
            else:
                st.session_state['c_gene_id'] = c_gene_id
                # Get transcripts
                st.session_state['c_transcripts'] = gene_fetcher.get_transcripts(c_gene_id)
                st.success(f"Found Gene ID: {c_gene_id}")
                
    if 'c_transcripts' in st.session_state:
        c_transcripts = st.session_state['c_transcripts']
        
        # Select Transcript
        c_transcript_options = {f"{t['name']} ({t['id']}) - {t['biotype']}": t for t in c_transcripts}
        c_selected_label = st.selectbox("Select Transcript for Cloning", options=list(c_transcript_options.keys()), key="c_trans_select")
        c_selected_transcript = c_transcript_options[c_selected_label]
        
        if st.button("Fetch CDS & Analyze Enzymes"):
            with st.spinner("Fetching CDS and analyzing restriction sites..."):
                # Fetch CDS
                cds_seq = gene_fetcher.get_sequence(c_selected_transcript['id'], 'cds')
                st.session_state['c_cds_seq'] = cds_seq
                
                # Analyze Enzymes
                import restriction_analyzer
                zeros, cutters = restriction_analyzer.analyze_restrictions(cds_seq)
                st.session_state['c_zeros'] = zeros
                st.session_state['c_cutters'] = cutters
                
        if 'c_cds_seq' in st.session_state:
            cds_seq = st.session_state['c_cds_seq']
            zeros = st.session_state['c_zeros']
            cutters = st.session_state['c_cutters']
            
            st.markdown(f"**CDS Sequence ({len(cds_seq)} bp)**")
            st.code(cds_seq, language="text")
            
            st.markdown("#### Restriction Enzyme Analysis")
            col_z, col_c = st.columns(2)
            with col_z:
                st.success(f"**Zero Cutters ({len(zeros)})** - Safe to use")
                st.write(", ".join(zeros))
            with col_c:
                st.error(f"**Cutters ({len(cutters)})** - Avoid these")
                st.write(", ".join(cutters))
                
            st.markdown("#### Design Primers")
            
            col_f_enz, col_r_enz = st.columns(2)
            with col_f_enz:
                fwd_enzyme = st.selectbox("Forward Enzyme (5')", ["None"] + zeros, key="fwd_enz")
            with col_r_enz:
                rev_enzyme = st.selectbox("Reverse Enzyme (3')", ["None"] + zeros, key="rev_enz")
                
            leader_seq = st.text_input("Leader Sequence (5' overhang)", value="GATA")
            
            if st.button("Generate Cloning Primers"):
                # Simple Logic: Take first ~20bp and last ~20bp
                # Add sites
                import restriction_analyzer
                
                # Forward
                fwd_bind = cds_seq[:20]
                fwd_site = restriction_analyzer.get_enzyme_site(fwd_enzyme) if fwd_enzyme != "None" else ""
                fwd_full = leader_seq + fwd_site + fwd_bind
                
                # Reverse
                # Last 20bp, Reverse Complement
                rev_bind_template = cds_seq[-20:]
                # We need reverse complement of the template to get the primer
                # Simple RC function
                def get_rc(seq):
                    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
                    return "".join(complement.get(base, base) for base in reversed(seq))
                
                rev_bind = get_rc(rev_bind_template)
                rev_site = restriction_analyzer.get_enzyme_site(rev_enzyme) if rev_enzyme != "None" else ""
                rev_full = leader_seq + rev_site + rev_bind
                
                # Calculate Tms (using primer3 just for Tm)
                fwd_tm_bind = primer3.calcTm(fwd_bind)
                rev_tm_bind = primer3.calcTm(rev_bind)
                
                st.markdown("### Generated Primers")
                
                col_res1, col_res2 = st.columns(2)
                with col_res1:
                    st.markdown("#### Forward Primer")
                    st.code(fwd_full, language="text")
                    st.markdown(f"**Structure**: `{leader_seq}` - `{fwd_site}` ({fwd_enzyme}) - `{fwd_bind}`")
                    st.markdown(f"**Binding Tm**: {fwd_tm_bind:.1f}°C")
                    
                with col_res2:
                    st.markdown("#### Reverse Primer")
                    st.code(rev_full, language="text")
                    st.markdown(f"**Structure**: `{leader_seq}` - `{rev_site}` ({rev_enzyme}) - `{rev_bind}`")
                    st.markdown(f"**Binding Tm**: {rev_tm_bind:.1f}°C")
                    
                st.info("Note: Binding Tm is for the gene-specific part only. Use this for the annealing temperature calculation.")

with tab4:
    st.markdown("### Promoter Primer Design (pGL3-Basic)")
    st.markdown("Design primers to clone the **Promoter Region** into the **pGL3-Basic** vector.")
    
    with st.form(key='promoter_search_form'):
        col_p_search, col_p_btn = st.columns([3, 1])
        with col_p_search:
            p_gene_name = st.text_input("Gene Symbol", placeholder="e.g. TP53")
        with col_p_btn:
            p_search_clicked = st.form_submit_button("Search Gene")
            
    if p_search_clicked and p_gene_name:
        with st.spinner(f"Searching for {p_gene_name}..."):
            p_gene_id = gene_fetcher.get_gene_id(p_gene_name)
            if not p_gene_id:
                st.error(f"Gene '{p_gene_name}' not found.")
            else:
                st.session_state['p_gene_id'] = p_gene_id
                st.session_state['p_transcripts'] = gene_fetcher.get_transcripts(p_gene_id)
                st.success(f"Found Gene ID: {p_gene_id}")

    if 'p_transcripts' in st.session_state:
        p_transcripts = st.session_state['p_transcripts']
        
        # Select Transcript (TSS)
        p_transcript_options = {f"{t['name']} ({t['id']}) - {t['biotype']}": t for t in p_transcripts}
        p_selected_label = st.selectbox("Select Transcript (defines TSS)", options=list(p_transcript_options.keys()), key="p_trans_select")
        p_selected_transcript = p_transcript_options[p_selected_label]
        
        st.markdown("#### Define Promoter Region (relative to TSS)")
        col_p_start, col_p_end = st.columns(2)
        with col_p_start:
            p_start_rel = st.number_input("Start (bp relative to TSS)", value=-2000, step=100, help="Negative values are upstream (promoter).")
        with col_p_end:
            p_end_rel = st.number_input("End (bp relative to TSS)", value=100, step=100, help="Positive values are downstream (5' UTR/Exon 1).")
            
        if p_start_rel >= p_end_rel:
            st.error("Start must be less than End.")
        
        if st.button("Fetch Promoter Sequence") and p_start_rel < p_end_rel:
            with st.spinner("Fetching promoter sequence..."):
                # Calculate Genomic Coordinates
                strand = p_selected_transcript['strand']
                chrom = p_selected_transcript['seq_region_name']
                
                if strand == 1:
                    tss = p_selected_transcript['start']
                    genomic_start = tss + p_start_rel
                    genomic_end = tss + p_end_rel
                else:
                    tss = p_selected_transcript['end']
                    # Strand -1: Upstream is higher coordinate
                    # Start (-2000) -> TSS + 2000
                    # End (+100) -> TSS - 100
                    # Genomic Start must be the lower value
                    genomic_start = tss - p_end_rel
                    genomic_end = tss - p_start_rel
                    
                # Fetch
                promoter_seq = gene_fetcher.get_genomic_sequence(chrom, genomic_start, genomic_end, strand)
                
                if promoter_seq:
                    st.session_state['p_seq'] = promoter_seq
                    st.session_state['p_start_rel'] = p_start_rel
                    st.session_state['p_end_rel'] = p_end_rel
                    
                    # Analyze pGL3 sites
                    import restriction_analyzer
                    pgl3_enzymes = restriction_analyzer.get_pgl3_enzymes()
                    
                    # Check which ones are safe (zero cutters)
                    zeros, cutters = restriction_analyzer.analyze_restrictions(promoter_seq)
                    
                    # Filter zeros to only include pGL3 enzymes
                    safe_pgl3 = [e for e in zeros if e in pgl3_enzymes]
                    unsafe_pgl3 = [e for e in cutters if e in pgl3_enzymes]
                    
                    st.session_state['p_safe_enzymes'] = safe_pgl3
                    st.session_state['p_unsafe_enzymes'] = unsafe_pgl3
                else:
                    st.error("Failed to fetch sequence. Check coordinates.")
                
        if 'p_seq' in st.session_state:
            p_seq = st.session_state['p_seq']
            safe_pgl3 = st.session_state['p_safe_enzymes']
            unsafe_pgl3 = st.session_state['p_unsafe_enzymes']
            
            st.markdown(f"**Promoter Sequence ({len(p_seq)} bp)**")
            st.code(p_seq, language="text")
            
            # Region Selection Slider
            st.markdown("#### Select Region to Amplify")
            st.markdown("Drag the slider to select the specific part of the promoter you want to clone.")
            region_range = st.slider(
                "Target Region (relative to fetched sequence)",
                min_value=0,
                max_value=len(p_seq),
                value=(0, len(p_seq)),
                step=10
            )
            
            target_start, target_end = region_range
            target_len = target_end - target_start
            st.info(f"Targeting region: {target_start} to {target_end} ({target_len} bp)")
            
            st.markdown("#### pGL3-Basic Restriction Analysis")
            # Show all pGL3 enzymes in dropdown, but warn if unsafe
            import restriction_analyzer
            pgl3_enzymes = restriction_analyzer.get_pgl3_enzymes()
            
            col_safe, col_unsafe = st.columns(2)
            with col_safe:
                st.success(f"**Safe Enzymes** (No internal cuts)")
                st.write(", ".join(safe_pgl3))
            with col_unsafe:
                st.error(f"**Unsafe Enzymes** (Cuts internal to full seq)")
                st.write(", ".join(unsafe_pgl3))
                
            st.markdown("#### Design Promoter Primers")
            col_pf, col_pr = st.columns(2)
            with col_pf:
                # Show all, but mark unsafe
                f_options = ["None"] + pgl3_enzymes
                pf_enzyme = st.selectbox("Forward Enzyme (5')", f_options, key="pf_enz")
                if pf_enzyme in unsafe_pgl3:
                    st.warning(f"⚠️ {pf_enzyme} cuts inside the fetched sequence!")
                    
            with col_pr:
                r_options = ["None"] + pgl3_enzymes
                pr_enzyme = st.selectbox("Reverse Enzyme (3')", r_options, key="pr_enz")
                if pr_enzyme in unsafe_pgl3:
                    st.warning(f"⚠️ {pr_enzyme} cuts inside the fetched sequence!")
                
            pleader_seq = st.text_input("Leader Sequence", value="GATA", key="pleader")
            
            if st.button("Generate Promoter Primers"):
                with st.spinner("Designing optimized primers with Primer3..."):
                    # Slice the target region
                    target_seq = p_seq[target_start:target_end]
                    
                    # We want primers at the ENDS of this target_seq.
                    # But we allow some flexibility (e.g., 50bp) for Primer3 to find good GC/Tm.
                    # We will run Primer3 on the target_seq.
                    
                    # Constraints:
                    # Left primer must start near 0 (e.g., 0-50)
                    # Right primer must start near end (e.g., len-50 to len)
                    
                    seq_args = {
                        'SEQUENCE_ID': 'promoter',
                        'SEQUENCE_TEMPLATE': target_seq,
                        'SEQUENCE_FORCE_LEFT_START': 0, # Try to force start at 0
                        'SEQUENCE_FORCE_LEFT_END': 50,  # Must end within first 50bp? No, FORCE_LEFT_START means "must be located at".
                        # Actually, SEQUENCE_FORCE_LEFT_START is an index.
                        # Better: SEQUENCE_PRIMER_PAIR_OK_REGION_LIST?
                        # Or just use SEQUENCE_INCLUDED_REGION and let it find best pair?
                        # If we want to clone the WHOLE thing, we need primers at the ends.
                    }
                    
                    # Let's use a simpler approach:
                    # Ask Primer3 to pick a left primer in the first 50bp
                    # And a right primer in the last 50bp.
                    # We can define 'SEQUENCE_PRIMER_PAIR_OK_REGION_LIST' isn't quite right.
                    
                    # We can use 'SEQUENCE_INCLUDED_REGION' = [0, len]
                    # And 'PRIMER_PRODUCT_SIZE_RANGE' = [len-100, len]
                    # This forces the product to be almost the full length.
                    
                    min_prod = max(50, len(target_seq) - 100)
                    max_prod = len(target_seq)
                    
                    global_args = {
                        'PRIMER_OPT_SIZE': 20,
                        'PRIMER_MIN_SIZE': 18,
                        'PRIMER_MAX_SIZE': 25,
                        'PRIMER_OPT_TM': 60.0,
                        'PRIMER_MIN_TM': 55.0,
                        'PRIMER_MAX_TM': 68.0, # Higher tolerance for GC rich
                        'PRIMER_MIN_GC': 20.0,
                        'PRIMER_MAX_GC': 80.0,
                        'PRIMER_PRODUCT_SIZE_RANGE': [[min_prod, max_prod]],
                        'PRIMER_NUM_RETURN': 1
                    }
                    
                    try:
                        results = primer3.bindings.designPrimers(seq_args, global_args)
                    except Exception as e:
                        st.error(f"Primer3 Error: {e}")
                        results = {}

                    if results.get('PRIMER_PAIR_NUM_RETURNED', 0) > 0:
                        # Get best pair
                        pf_bind = results['PRIMER_LEFT_0_SEQUENCE']
                        pr_bind = results['PRIMER_RIGHT_0_SEQUENCE']
                        pf_tm_bind = results['PRIMER_LEFT_0_TM']
                        pr_tm_bind = results['PRIMER_RIGHT_0_TM']
                        
                        # Add Sites
                        import restriction_analyzer
                        pf_site = restriction_analyzer.get_enzyme_site(pf_enzyme) if pf_enzyme != "None" else ""
                        pf_full = pleader_seq + pf_site + pf_bind
                        
                        pr_site = restriction_analyzer.get_enzyme_site(pr_enzyme) if pr_enzyme != "None" else ""
                        pr_full = pleader_seq + pr_site + pr_bind
                        
                        st.markdown("### Generated Promoter Primers")
                        col_res1, col_res2 = st.columns(2)
                        with col_res1:
                            st.markdown("#### Forward Primer")
                            st.code(pf_full, language="text")
                            st.markdown(f"**Binding Sequence**: `{pf_bind}`")
                            st.markdown(f"**Tm (Bind):** {pf_tm_bind:.1f}°C")
                        with col_res2:
                            st.markdown("#### Reverse Primer")
                            st.code(pr_full, language="text")
                            st.markdown(f"**Binding Sequence**: `{pr_bind}`")
                            st.markdown(f"**Tm (Bind):** {pr_tm_bind:.1f}°C")
                            
                        st.success(f"Primers amplify {results['PRIMER_PAIR_0_PRODUCT_SIZE']} bp of the {target_len} bp target.")
                    else:
                        st.warning("Could not find primers matching constraints. Try widening the region or adjusting Tm.")
                        # Fallback to manual ends if Primer3 fails?
                        st.markdown("**Fallback (Manual Ends):**")
                        # ... (Previous logic could go here, but let's encourage parameter tuning)



