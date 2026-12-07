"""Verify Fig. 4 against assembly CDS translations, recalled proteins and the actual SBML pair."""
from pathlib import Path
from collections import defaultdict
import csv
import gzip
import hashlib
from urllib.parse import unquote

from Bio import SeqIO
from lxml import etree as ET

root=Path(__file__).resolve().parent
inputs=root/"locus_inputs"
species=[("GCF_000230275.1","A. intestini","RyC-MR95"),("GCF_000159375.2","L. ruminis","ATCC 25644")]
targets={
    "ACIN_RS01760":("udp","R_rxn01366_c0","uridine phosphorolysis","WP_009015870.1"),
    "ACIN_RS07000":("uraA","R_rxn05197_c0","uracil permease; transporter direction not assigned by annotation","WP_009016356.1"),
    "HMPREF0542_RS00525":("upp","R_rxn00711_c0","uracil salvage to UMP","WP_003698760.1"),
    "HMPREF0542_RS02260":("pyrR","R_rxn00711_c0","pyr operon regulation / uracil salvage","WP_003693967.1")}
def readfa(path):
    with gzip.open(path,"rt",encoding="utf8") as f:return list(SeqIO.parse(f,"fasta"))
def table(name,rows):
    with (root/name).open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(rows)
def audit():
    paths=[root/"models"/("RS_"+a+".xml") for a,_,_ in species]
    rows=[]; associations=[]
    for i,(asm,sp,strain) in enumerate(species):
        contigs={r.id:r.seq for r in readfa(inputs/("RS_"+asm+".fna.gz"))}
        proteins=readfa(inputs/("RS_"+asm+".recalled.faa.gz"))
        by_seq=defaultdict(list)
        for rec in proteins:by_seq[str(rec.seq).rstrip("*")].append(rec)
        model=ET.parse(str(paths[i]))
        with gzip.open(inputs/(asm+".gff.gz"),"rt",encoding="utf8") as gf:
            for line in gf:
                if "\tCDS\t" not in line:continue
                fields=line.rstrip().split("\t")
                attrs={k:unquote(v) for k,v in (s.split("=",1) for s in fields[8].split(";") if "=" in s)}
                locus=attrs.get("locus_tag")
                if locus not in targets:continue
                gn,rx,role,wp=targets[locus]
                assert gn==attrs["gene"] and wp==attrs["protein_id"] and fields[7]=="0"
                contig,start,end,strand=fields[0],int(fields[3]),int(fields[4]),fields[6]
                cds=contigs[contig][start-1:end]
                if strand=="-":cds=cds.reverse_complement()
                aa=str(cds.translate(table=int(attrs["transl_table"]),cds=True))
                hit,=by_seq[aa]
                hs=hit.description.split(" # ")
                assert int(hs[1])==start and int(hs[2])==end and int(hs[3])==(1 if strand=="+" else -1)
                reaction,=model.xpath('//*[local-name()="reaction" and @id=$r]',r=rx)
                genes=[next(iter(e.attrib.values())) for e in reaction.xpath('.//*[local-name()="geneProductRef"]')]
                rows.append(dict(species=sp,strain=strain,assembly=asm,contig=contig,start_1based=start,end_1based=end,strand=strand,locus_tag=locus,gene=gn,refseq_protein=wp,refseq_product=attrs["product"],role=role,model_reaction=rx,model_reaction_name=reaction.get("name"),protein_length=len(aa),aa_sha256=hashlib.sha256(aa.encode()).hexdigest(),recalled_prodigal_id=hit.id,amino_acid_identity_pct=100,coverage_pct=100,sequence_reference="RefSeq CDS translated from original assembly; independent recalled protein",original_model_faa="not supplied",locus_assignment="RefSeq annotation, exact recalled sequence and coordinates"))
                for gene in genes:
                    g,=model.xpath('//*[local-name()="geneProduct" and @*[local-name()="id"]=$g]',g=gene)
                    associations.append(dict(strain=strain,model_reaction=rx,sbml_gene_id=gene,model_homology_ref=";".join(g.xpath('.//@*[local-name()="resource"]')),original_faa_verified=False))
        tr="R_rxn05197_c0"
        if i==1:
            g,=model.xpath('//*[local-name()="reaction" and @id=$r]',r=tr)
            assert not g.xpath('.//*[local-name()="geneProductRef"]')
            associations.append(dict(strain=strain,model_reaction=tr,sbml_gene_id="",model_homology_ref="",original_faa_verified=False))
    assert set(r["locus_tag"] for r in rows)==set(targets)
    rows.sort(key=lambda x:(x["strain"],x["start_1based"]))
    table("uracil_gene_loci.tsv",rows)
    table("uracil_model_associations.tsv",list({(r["strain"],r["model_reaction"],r["sbml_gene_id"]):r for r in associations}.values()))
    print("Verified the four loci, translated proteins and SBML gene annotations.")

if __name__=="__main__":audit()
