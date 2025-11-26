from Bio.Restriction import *
from Bio.Seq import Seq

# Common enzymes used in cloning (MCS of typical plasmids like pET, pcDNA)
COMMON_ENZYMES = [
    BamHI, EcoRI, HindIII, NcoI, NdeI, NotI, XhoI, XbaI, SalI, SacI, KpnI, 
    PstI, SpeI, ClaI, EcoRV, SmaI, AgeI, BglII, DraI
]

def analyze_restrictions(sequence_str):
    """
    Analyzes the sequence for restriction sites.
    Returns:
    - zero_cutters: List of enzyme names that do NOT cut the sequence.
    - cutters: List of enzyme names that DO cut the sequence.
    """
    if not sequence_str:
        return [], []
        
    seq = Seq(sequence_str)
    rb = RestrictionBatch(COMMON_ENZYMES)
    analysis = rb.search(seq)
    
    zero_cutters = []
    cutters = []
    
    for enzyme, cuts in analysis.items():
        if len(cuts) == 0:
            zero_cutters.append(str(enzyme))
        else:
            cutters.append(str(enzyme))
            
    return sorted(zero_cutters), sorted(cutters)

def get_enzyme_site(enzyme_name):
    """
    Returns the recognition site sequence for a given enzyme name.
    """
    # Bio.Restriction objects have a 'site' attribute
    # We need to find the object from the name
    
    # Simple lookup from our common list
    for enzyme in COMMON_ENZYMES:
        if str(enzyme) == enzyme_name:
            return enzyme.site
            
    return ""
