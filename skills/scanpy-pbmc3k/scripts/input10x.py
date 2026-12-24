"""Download a fixed public archive and extract only the three verified matrix inputs."""
import hashlib, pathlib, sys, tarfile, urllib.request
url="https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz"
digest="847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5"
def fetch(root):
    root=pathlib.Path(root)
    root.mkdir(parents=True,exist_ok=True)
    archive=root/"data.tar.gz"
    if not archive.exists():
        with urllib.request.urlopen(url,timeout=120) as src: data=src.read(9000000)
        if hashlib.sha256(data).hexdigest()!=digest: raise ValueError("Download hash mismatch")
        with archive.open('xb') as h: h.write(data)
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=digest: raise ValueError("Archive hash mismatch")
    base="filtered_gene_bc_matrices/hg19"
    dst=root/base
    dst.mkdir(parents=True,exist_ok=True)
    with tarfile.open(archive) as z:
        for name in ("barcodes.tsv","genes.tsv","matrix.mtx"):
            raw=z.extractfile(base+"/"+name).read()
            p=dst/name
            if p.exists():
                if raw!=p.read_bytes(): raise ValueError("Existing inputs differ")
            else:
                with p.open('xb') as f:f.write(raw)
    return dst
if __name__=="__main__":print(fetch(sys.argv[1]))
