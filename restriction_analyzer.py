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

# Enzymes in pGL3-Basic MCS
PGL3_BASIC_ENZYMES = [
    'KpnI', 'SacI', 'MluI', 'NheI', 'SmaI', 'XhoI', 'BglII', 'HindIII'
]

def get_pgl3_enzymes():
    """Returns the list of enzymes available in pGL3-Basic MCS."""
    return PGL3_BASIC_ENZYMES

def get_enzyme_site(enzyme_name):
    """
    Returns the recognition site sequence for a given enzyme name.
    """
    # Bio.Restriction objects have a 'site' attribute
    # We need to find the object from the name
    
    # Check in COMMON_ENZYMES first
    for enzyme in COMMON_ENZYMES:
        if str(enzyme) == enzyme_name:
            return enzyme.site
            
    # Also check if we can import it dynamically if not in common list
    # But for now, let's ensure our PGL3 list is covered.
    # We need to add MluI to COMMON_ENZYMES or handle it.
    
    # Let's expand the search to all Bio.Restriction enzymes if needed, 
    # but simpler to just ensure they are in the import.
    # Bio.Restriction imports all enzymes into the namespace.
    # We can use eval(enzyme_name) but that's risky.
    # Better: use RestrictionBatch([enzyme_name]).
    
    try:
        rb = RestrictionBatch([enzyme_name])
        enzyme = list(rb)[0]
        return enzyme.site
    except:
        return ""

