"""Output is buffered, so when the disk fills up, the failure may not be visible
until the file is closed.  This is simulated with a file size limit slightly
smaller than the output file of interest, and larger than all the others.

Usage: python3 check_close.py {plink2} [up to 2 extra plink2 args]
"""

import os
import random
import resource
import signal
import subprocess
import sys

plink2 = sys.argv[1:]
failed = 0
rng = random.Random(1)


def write(fname, text):
    with open(fname, "w") as f:
        f.write(text)


def fixture(sample_ct, variant_ct):
    geno = [[rng.choice(("A A", "A G", "G G")) for _ in range(variant_ct)] for _ in range(sample_ct)]
    ids = ["variant_with_long_name_%04d" % i for i in range(variant_ct)]
    fam = ["F i%d 0 0 1 %d" % (i, 1 + i % 2) for i in range(sample_ct)]
    write("tmp_p.map", "".join("1 %s 0 %d\n" % (v, i + 1) for i, v in enumerate(ids)))
    write("tmp_p.ped", "".join("%s %s\n" % (f, " ".join(g)) for f, g in zip(fam, geno)))
    write("tmp_t.tfam", "".join(f + "\n" for f in fam))
    write("tmp_t.tped", "".join("1 %s 0 %d %s\n" % (v, j + 1, " ".join(g[j] for g in geno)) for j, v in enumerate(ids)))
    write("tmp_q.txt", "#FID IID Q\n" + "".join("F i%d %.4f\n" % (i, rng.gauss(0, 1)) for i in range(sample_ct)))
    write("tmp_alleles.txt", "".join("%s C T C T\n" % v for v in ids))
    subprocess.check_call(plink2 + ["--pedmap", "tmp_p", "--make-bed", "--out", "tmp_b"], stdout=subprocess.DEVNULL)


def run(flags, limit=None):
    for fname in os.listdir("."):
        if fname.startswith("plink2_out"):
            os.remove(fname)

    def set_limit():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (limit, limit))

    p = subprocess.run(
        plink2 + flags.split() + ["--seed", "1", "--out", "plink2_out"],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        preexec_fn=set_limit if limit else None,
    )
    return p.returncode, p.stdout.decode()


def check(flags, suffix):
    global failed
    code, text = run(flags)
    if code:
        sys.exit("unexpected failure: %s\n%s" % (flags, text))
    sizes = {f: os.path.getsize(f) for f in os.listdir(".") if f.startswith("plink2_out")}
    size = sizes.pop("plink2_out" + suffix)
    limit = size - 64
    # leave some room for a longer log
    if limit < max(sizes.values()) + 256:
        sys.exit("bad test setup: %s %d %s" % (flags, size, sizes))
    code, text = run(flags, limit)
    ok = code != 0 and "write failure" in text
    print("%s: %s %s" % ("ok" if ok else "FAILED", flags, suffix))
    if not ok:
        print(code, text)
        failed = 1


fixture(40, 100)
check("--pedmap tmp_p", ".pvar")
check("--tfile tmp_t", ".pvar")
check("--bfile tmp_b --r2-unphased --ld-window-r2 0", ".vcor")
check("--bfile tmp_b --r2-unphased square", ".unphased.vcor2")
check("--bfile tmp_b --r2-unphased square bin", ".unphased.vcor2.bin")
check("--bfile tmp_b --update-alleles tmp_alleles.txt --make-just-fam", ".allele.no.snp")
fixture(40, 3)
check("--bfile tmp_b --glm allow-no-covars firth mperm=400 --mperm-save", ".PHENO1.glm.firth.mperm.dump.best")
check("--bfile tmp_b --glm allow-no-covars mperm=400 --mperm-save --pheno tmp_q.txt --pheno-name Q", ".Q.glm.linear.mperm.dump.best")

sys.exit(failed)
