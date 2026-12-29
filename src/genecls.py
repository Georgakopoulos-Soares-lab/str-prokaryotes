# functional classes from annotation names; the first matching rule wins
import re
RULES=[('Hypothetical or uncharacterized',r'hypothetical protein|uncharacteri[sz]ed|^DUF\d+|DUF\d+ (domain|family)|unknown function|^UPF\d+|UPF\d+ family'),
('Toxin-antitoxin',r'antitoxin|toxin-antitoxin|\btoxin\b.*(family|system)|addiction module|four helix bundle protein$^|type II toxin'),
('Restriction-modification',r'restriction|(DNA|type I+|N-6|N6|adenine|cytosine|site-specific).*(methyltransferase|methylase)|modification methylase|specificity (subunit|protein)|HsdM|HsdR'),
('Phage defense, CRISPR',r'CRISPR|Cas\d|abortive infection|\bAbi|retron|defen[sc]e system|BREX|Cascade|anti-phage'),
('Transposase, integrase',r'transposase|integrase|IS\d+ family|insertion element|recombinase family|reverse transcriptase|resolvase|conjugat|mobiliz|relaxase|plasmid'),
('Phage',r'phage|capsid|terminase|portal protein|holin|tail (fiber|protein|tape|sheath|assembly)|baseplate|virion'),
('Pili, adhesins, autotransporters',r'autotransporter|adhesin|adhesion|h[a]?emagglutinin|fimbri|pilin|pilus|pili\b|type IV pil|S-layer|intimin|invasin|YadA|curli|surface protein|surface-anchor|LPXTG|cell wall anchor|Ig-like|fibronectin type III|collagen|cadherin|opacity|Opa\b|PE family|PPE family|PE-PGRS|cell surface'),
('Outer membrane, iron uptake',r'TonB|outer membrane|porin|siderophore|h[a]?emoglobin|heme|BamA|transferrin|lactoferrin'),
('Sugar polymers: LPS, capsule',r'glycosyl ?transferase|lipopolysaccharide|O-antigen|capsul|polysaccharide|lipooligosaccharide|lipid A|heptosyltransferase|exopolysaccharide|polymerase Wzy|flippase|sialyl|teichoic|cellulose synth'),
('Flagella, chemotaxis',r'flagell|chemotaxis|motility'),
('Secretion systems',r'secretion|T\dSS|\bTat|Sec[A-Y]\b|VgrG|Hcp|Rhs|type VI|type III|effector'),
('Regulators, signaling',r'transcription(al)? (regulator|repressor|activator|factor)|regulator|repressor|sigma|histidine kinase|sensor|GGDEF|EAL domain|cyclic|helix-turn-helix|HTH|DNA-binding protein|two-component|serine/threonine.*kinase'),
('Replication, repair, recombination',r'DNA (polymerase|gyrase|topoisomerase|helicase|ligase|repair|primase|mismatch|replication|recombination|glycosylase|translocase)|helicase|topoisomerase|MutS|MutL|exonuclease|excinuclease|Rec[A-Z]\b|Uvr|Holliday|replicat|partition|nucleoid|chromosome segregation|endonuclease|RadA'),
('Translation',r'ribosom|tRNA|elongation factor|initiation factor|aminoacyl|release factor|rRNA|translation|peptide chain'),
('RNA synthesis and decay',r'RNA polymerase|ribonuclease|RNase|transcription|RNA-binding|cold[- ]shock|RNA helicase'),
('Cell wall, division',r'peptidoglycan|penicillin-binding|murein|cell division|Fts[A-Z]|UDP-N-acetylmur|alanyl-D-alanine|D-alanine|septum|rod shape|lytic|transpeptidase|LysM|SH3 domain|N-acetylmuramoyl|cell wall'),
('Proteases, chaperones',r'protease|peptidase|chaperon|GroE|DnaK|DnaJ|Clp|Lon\b|proteasome|heat shock|disulfide|peptidyl-prolyl|trigger factor'),
('Polyketide, peptide synthases',r'polyketide|non-ribosomal|nonribosomal|amino acid adenylation|acyl carrier|condensation domain|beta-ketoacyl synthase N'),
('Transporters',r'transporter|permease|ABC|MFS|efflux|symport|antiport|channel|uptake|exporter|importer|substrate-binding|P-type ATPase|PTS '),
('Other lipoproteins, membrane',r'lipoprotein|membrane'),
('Metabolic enzymes',r'ase\b|ase[ ,/]|enzyme|cytochrome|ferredoxin|oxidase|NADH|ATP synthase|thioredoxin|biosynth|cofactor')]
RX=[(n,re.compile(r,re.I if n not in('Pili, adhesins, autotransporters',) else re.I)) for n,r in RULES]
def cls(p):
    if not p: return 'Hypothetical or uncharacterized'
    for n,r in RX:
        if r.search(p): return n
    return 'Other named'
