# Writes ord_extra.vcf, the ordinal-specific separation fixture, from
# ../TEST_GLM_MULTINOMIAL/pheno.txt (CAT levels in natural-sort order: alpha <
# beta < delta < gamma).  One ALT copy goes to every third sample of the
# selected level(s), everyone else is homozygous REF:
#   osep_top: gamma only.  A1 counts increase with the level, so the
#     maximum-likelihood estimate does not exist (SEPARATION).
#   osep_bottom: alpha only, the decreasing case.
#   omid: beta only.  The multinomial model would be separated, but the
#     proportional-odds model is not: one coefficient cannot set a middle
#     level apart.
#   omid_top: beta and gamma.  Not ordered either.
# Usage: awk -f make_extra.awk ../TEST_GLM_MULTINOMIAL/pheno.txt > ord_extra.vcf
BEGIN {
  FS = "\t"
  OFS = "\t"
  split("osep_top osep_bottom omid omid_top", names, " ")
  sel["osep_top"] = "gamma"
  sel["osep_bottom"] = "alpha"
  sel["omid"] = "beta"
  sel["omid_top"] = "beta,gamma"
}
NR == 1 { next }
{
  ++n
  iid[n] = $1
  cat[n] = $2
}
END {
  print "##fileformat=VCFv4.2"
  print "##contig=<ID=2>"
  print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
  hdr = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
  for (i = 1; i <= n; ++i) { hdr = hdr "\t" iid[i] }
  print hdr
  for (v = 1; v <= 4; ++v) {
    name = names[v]
    line = "2\t" (v * 1000) "\t" name "\tA\tG\t.\t.\t.\tGT"
    delete seen
    for (i = 1; i <= n; ++i) {
      gt = "0/0"
      if (index("," sel[name] ",", "," cat[i] ",")) {
        if ((seen[cat[i]]++) % 3 == 0) { gt = "0/1" }
      }
      line = line "\t" gt
    }
    print line
  }
}
