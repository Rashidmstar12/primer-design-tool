import requests
import sys

SERVER = "https://rest.ensembl.org"

def get_gene_id(gene_name, species="homo_sapiens"):
    """
    Fetches the Ensembl Gene ID for a given gene symbol.
    """
    ext = f"/lookup/symbol/{species}/{gene_name}?"
    r = requests.get(SERVER + ext, headers={"Content-Type": "application/json"})
    
    if not r.ok:
        return None
    
    decoded = r.json()
    return decoded.get('id')

def get_transcripts(gene_id):
    """
    Fetches all transcripts for a given Gene ID.
    Returns a list of dictionaries with transcript info.
    """
    ext = f"/lookup/id/{gene_id}?expand=1"
    r = requests.get(SERVER + ext, headers={"Content-Type": "application/json"})
    
    if not r.ok:
        return []
    
    decoded = r.json()
    transcripts = decoded.get('Transcript', [])
    
    # Filter and format
    results = []
    for t in transcripts:
        # Calculate CDS length and 5' UTR length if available
        cds_len = 0
        utr5_len = 0
        
        if 'Translation' in t:
            cds_len = t['Translation'].get('length', 0) * 3 # AA length * 3
            
            # Calculate 5' UTR Length
            # This is tricky without full sequence analysis, but we can infer it.
            # cDNA Length = UTR5 + CDS + UTR3
            # We know genomic start/end of Transcript and Translation.
            
            # Get genomic coordinates
            t_start = t['start']
            t_end = t['end']
            cds_start = t['Translation']['start']
            cds_end = t['Translation']['end']
            strand = t['strand']
            
            # Get Exons to calculate spliced lengths
            exons = t.get('Exon', [])
            exons.sort(key=lambda x: x['start'])
            
            if strand == 1:
                # Forward Strand: UTR5 is from Transcript Start to CDS Start
                # We need to sum the lengths of all exon parts that fall in this region [t_start, cds_start)
                
                current_pos = 0
                for exon in exons:
                    e_start = exon['start']
                    e_end = exon['end']
                    
                    # Check overlap with UTR5 region [t_start, cds_start - 1]
                    # Actually, we just need to count bases before cds_start
                    
                    if e_end < cds_start:
                        # Full exon is in UTR5
                        utr5_len += (e_end - e_start + 1)
                    elif e_start < cds_start <= e_end:
                        # CDS starts inside this exon
                        utr5_len += (cds_start - e_start)
                        break # We reached the CDS start
                        
            else:
                # Reverse Strand: UTR5 is from Transcript End to CDS End (since transcription is 5'->3' which is high->low genomic)
                # Region is (cds_end, t_end]
                
                # Sort exons in reverse (high to low)
                rev_exons = sorted(exons, key=lambda x: x['end'], reverse=True)
                
                for exon in rev_exons:
                    e_start = exon['start']
                    e_end = exon['end']
                    
                    if e_start > cds_end:
                        # Full exon is in UTR5 (genomically "after" CDS, but biologically "before")
                        utr5_len += (e_end - e_start + 1)
                    elif e_start <= cds_end < e_end:
                        # CDS starts inside this exon (at cds_end)
                        utr5_len += (e_end - cds_end)
                        break
            
        t_info = {
            'id': t['id'],
            'name': t.get('display_name', t['id']),
            'biotype': t.get('biotype', 'unknown'),
            'is_canonical': t.get('is_canonical', 0),
            'length': t.get('end', 0) - t.get('start', 0), # Genomic length
            'cds_length': cds_len,
            'utr5_length': utr5_len,
            'exons': t.get('Exon', []),
            'seq_region_name': t.get('seq_region_name', 'unknown'),
            'start': t['start'],
            'end': t['end'],
            'strand': t['strand']
        }
        results.append(t_info)
        
    # Sort: Canonical first, then protein_coding, then length
    results.sort(key=lambda x: (x['is_canonical'], x['biotype'] == 'protein_coding', x['length']), reverse=True)
    return results

def get_sequence(transcript_id, seq_type='cdna'):
    """
    Fetches the sequence for a transcript.
    seq_type: 'cdna' or 'cds'
    """
    ext = f"/sequence/id/{transcript_id}?type={seq_type}"
    r = requests.get(SERVER + ext, headers={"Content-Type": "text/plain"})
    
    if not r.ok:
        return None
    
    return r.text

def get_exon_details(transcript_data):
    """
    Calculates the cDNA coordinates for each exon.
    Returns a list of exons with 'cdna_start' and 'cdna_end'.
    """
    exons = transcript_data.get('exons', [])
    if not exons:
        return []

    # 1. Sort exons by genomic position
    exons.sort(key=lambda x: x['start'])
    
    # 2. Check strand
    strand = exons[0].get('strand', 1) # 1 or -1
    
    if strand == -1:
        exons.reverse()
        
    current_cdna_pos = 1
    detailed_exons = []
    
    for i, exon in enumerate(exons):
        length = exon['end'] - exon['start'] + 1
        
        exon_info = exon.copy()
        exon_info['exon_number'] = i + 1
        exon_info['length'] = length
        exon_info['cdna_start'] = current_cdna_pos
        exon_info['cdna_end'] = current_cdna_pos + length - 1
        
        detailed_exons.append(exon_info)
        current_cdna_pos += length
            
    return detailed_exons

def get_exon_junctions(transcript_data):
    """
    Returns a list of junctions based on cDNA coordinates.
    """
    detailed_exons = get_exon_details(transcript_data)
    junctions = []
    
    for i in range(len(detailed_exons) - 1):
        junctions.append({
            'exon_number': detailed_exons[i]['exon_number'],
            'next_exon': detailed_exons[i+1]['exon_number'],
            'cdna_position': detailed_exons[i]['cdna_end']
        })
            
    return junctions

def get_promoter_sequence(transcript_id, upstream_bp=2000, downstream_bp=100):
    """
    Fetches the promoter sequence (upstream of TSS) for a given transcript.
    Includes a small downstream region (5' UTR/Exon 1) to ensure TSS inclusion.
    """
    server = "https://rest.ensembl.org"
    ext = f"/sequence/id/{transcript_id}?expand_upstream={upstream_bp};expand_downstream={downstream_bp};type=genomic"
    
    r = requests.get(server+ext, headers={ "Content-Type" : "text/plain"})
    
    if not r.ok:
        return None
        
    return r.text

def get_genomic_sequence(region, start, end, strand=1):
    """
    Fetches genomic sequence for a specific region.
    region: chromosome name (e.g., '1', 'X')
    start, end: genomic coordinates (1-based)
    strand: 1 or -1
    """
    server = "https://rest.ensembl.org"
    ext = f"/sequence/region/human/{region}:{start}..{end}:{strand}?"
    
    r = requests.get(server+ext, headers={ "Content-Type" : "text/plain"})
    
    if not r.ok:
        return None
        
    return r.text
