# gen_symbcon.awk -- generate symbcon.h (the table returned by mosekopt('symbcon'))
# from the enum constants and numeric #defines in mosek.h.
# Usage: awk -f gen_symbcon.awk mosek.h > symbcon.h
BEGIN {
  print "/* Generated from mosek.h by gen_symbcon.awk -- do not edit. */"
  print "typedef struct { const char *name; double value; } symbcon_entry;"
  print "static const symbcon_entry symbcon_table[] = {"
}
# enum members with an explicit value:   MSK_BK_LO = 0,
/^[ \t]+MSK_[A-Z0-9_]+[ \t]*=[ \t]*-?[0-9]+,?[ \t]*$/ {
  line = $0
  gsub(/[ \t,]/, "", line)
  split(line, kv, "=")
  if (!(kv[1] in seen)) { seen[kv[1]] = 1; printf "  {\"%s\", %s},\n", kv[1], kv[2] }
  next
}
# numeric #defines:   #define MSK_INFINITY 1.0e30
/^#define[ \t]+MSK_[A-Z0-9_]+[ \t]+-?[0-9][0-9.eE+-]*[ \t]*$/ {
  if (!($2 in seen)) { seen[$2] = 1; printf "  {\"%s\", %s},\n", $2, $3 }
  next
}
END {
  print "  {0, 0}"
  print "};"
}
