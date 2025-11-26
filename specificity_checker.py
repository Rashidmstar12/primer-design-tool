from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML
import io

def check_specificity(fwd_seq, rev_seq):
    """
    Checks the specificity of the primer pair using NCBI BLAST.
    Returns a list of hits that match BOTH primers.
    """
    # We will query both primers. 
    # To save API calls, we can concatenate them with a spacer, or just run two queries.
    # Running two queries is safer for parsing.
    
    # 1. BLAST Forward Primer
    # Use 'blastn' against 'refseq_rna' (mRNA database)
    # Expect short matches, so adjust parameters.
    # word_size=7 is good for short sequences.
    
    try:
        # We need to be careful with API limits. This is a demo implementation.
        # In production, we should cache results.
        
        # Query Fwd
        result_handle_fwd = NCBIWWW.qblast("blastn", "refseq_rna", fwd_seq, entrez_query="Homo sapiens[Organism]", word_size=7, expect=1000)
        blast_record_fwd = NCBIXML.read(result_handle_fwd)
        
        # Query Rev
        result_handle_rev = NCBIWWW.qblast("blastn", "refseq_rna", rev_seq, entrez_query="Homo sapiens[Organism]", word_size=7, expect=1000)
        blast_record_rev = NCBIXML.read(result_handle_rev)
        
        # Parse Hits
        # We want to find transcripts (Accessions) that appear in BOTH lists.
        
        fwd_hits = {} # Accession -> Alignment
        for alignment in blast_record_fwd.alignments:
            # Check for 100% identity or close to it
            for hsp in alignment.hsps:
                if hsp.identities == len(fwd_seq): # Perfect match
                     fwd_hits[alignment.accession] = alignment.title
                     
        rev_hits = {}
        for alignment in blast_record_rev.alignments:
            for hsp in alignment.hsps:
                if hsp.identities == len(rev_seq): # Perfect match
                    rev_hits[alignment.accession] = alignment.title
                    
        # Find Intersection
        common_hits = []
        for acc, title in fwd_hits.items():
            if acc in rev_hits:
                # This transcript binds both primers!
                # Extract Gene Name from title if possible
                # Title format: "gi|...|ref|NM_001126114.2| Homo sapiens tumor protein p53 (TP53), transcript variant 1, mRNA"
                
                gene_name = "Unknown"
                if "(" in title and ")" in title:
                    parts = title.split("(")
                    if len(parts) > 1:
                        gene_name = parts[-1].split(")")[0]
                
                common_hits.append({
                    'accession': acc,
                    'description': title,
                    'gene': gene_name
                })
                
        return common_hits

    except Exception as e:
        return {"error": str(e)}
