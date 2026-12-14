# Emits a VCF whose variants .pgen stores mostly sparsely: rare variants,
# near-fixed ALT variants, almost-all-het variants, almost-all-missing
# variants, and monomorphic ones, plus a few dense variants.  Each rare
# variant and each dense variant is followed by a near-copy, so that .pgen
# LD-compresses some sparse and some dense records.  Autosomes and chrX.
BEGIN {
  OFS = "\t";
  # Sample count; can be overridden with -v ns=<count>.
  if (!ns) {
    ns = 400;
  }
  base = 5000000;
  srand(23);
  print "##fileformat=VCFv4.2";
  print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">";
  split("1 2 X", chrs, " ");
  for (i = 1; i <= 3; ++i) {
    print "##contig=<ID=" chrs[i] ">";
  }
  line = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
  for (s = 0; s != ns; ++s) {
    line = line "\ts" sprintf("%03d", s);
  }
  print line;
  split("180 180 72", cts, " ");
  vid = 0;
  for (i = 1; i <= 3; ++i) {
    c = chrs[i];
    for (j = 0; j != cts[i]; ++j) {
      ++vid;
      kind = j % 9;
      row = c OFS (base + j * 137) OFS "v" vid OFS "A" OFS "G" OFS "." OFS "." OFS "." OFS "GT";
      for (s = 0; s != ns; ++s) {
        # same sex convention as make_vcf.awk
        hap = (c == "X" && (s % 2 == 0));
        if (kind == 0) {
          # rare ALT, rare missing
          pmiss = 0.01; p1 = 0.01; p2 = 0.002; dflt = 0;
        } else if (kind == 1) {
          # near-copy of kind 0
          dflt = -2;
        } else if (kind == 2) {
          # monomorphic, no missing calls: empty difflist
          pmiss = 0; p1 = 0; p2 = 0; dflt = 0;
        } else if (kind == 3) {
          # near-fixed ALT: common genotype is hom-ALT
          pmiss = 0.01; p1 = 0.02; p2 = 0.005; dflt = 2;
        } else if (kind == 4) {
          # almost all missing: common genotype is missing
          pmiss = -1; p1 = 0.01; p2 = 0.01; dflt = 3;
        } else if (kind == 5) {
          # almost all het: common genotype is het
          pmiss = 0.01; p1 = 0.01; p2 = 0.01; dflt = 1;
        } else if (kind == 6) {
          # single missing call
          pmiss = (s == (vid * 7) % ns)? 1 : 0; p1 = 0; p2 = 0; dflt = 0;
        } else {
          # dense; kind 8 is mostly a copy of kind 7
          dflt = -1;
        }
        if (dflt == -2) {
          geno = g[s];
          if (rand() < 0.005) {
            geno = (geno == 3)? 0 : 3;
          }
        } else if (dflt == -1) {
          if (kind == 7 || rand() < 0.03) {
            r = rand();
            g[s] = (r < 0.05)? 3 : ((r < 0.4)? 0 : ((r < 0.75)? 1 : 2));
          }
          geno = g[s];
        } else if (dflt == 3) {
          r = rand();
          geno = (r < p1)? 0 : ((r < p1 + p2)? 1 : 3);
        } else {
          r = rand();
          if (r < pmiss) {
            geno = 3;
          } else {
            r = rand();
            if (r < p1) {
              geno = (dflt == 1)? 0 : 1;
            } else if (r < p1 + p2) {
              geno = (dflt == 2)? 0 : 2;
            } else {
              geno = dflt;
            }
          }
        }
        if (hap) {
          # het calls are kept, to exercise heterozygous-haploid counting
          row = row OFS ((geno == 3)? "." : ((geno == 0)? "0" : ((geno == 2)? "1" : "0/1")));
        } else {
          row = row OFS ((geno == 3)? "./." : ((geno == 0)? "0/0" : ((geno == 1)? "0/1" : "1/1")));
        }
      }
      print row;
      if (kind == 0) {
        # remember kind 0's genotypes for kind 1
        n = split(row, fields, OFS);
        for (s = 0; s != ns; ++s) {
          f = fields[s + 10];
          g[s] = (f ~ /\./)? 3 : ((f == "0" || f == "0/0")? 0 : ((f == "1/1" || f == "1")? 2 : 1));
        }
      }
    }
  }
}
