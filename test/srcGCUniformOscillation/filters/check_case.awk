# Read one linked SW-1 stdout. The C++ fixture independently replays the
# RHS and particle/field work and checks every survivor and contact. Count
# those witnesses explicitly so disabling an observer cannot give a PASS.
# Successful Table checks have an empty .diff, as for DiffNum.pl.
function fail(message) { print label ": " message; bad=1 }
function number(x) { return x ~ /^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([Ee][+-]?[0-9]+)?$/ }
BEGIN {
    selected=label; sub(/-1r$/, "", selected)
    ranks=(selected==label ? 4 : 1)
    filter=(selected ~ /^bounded-/ ? "bounded-body" : selected=="off-sphere" ? "off" : selected)
    axis=(filter=="flat-seam" ? "y" : "none")
    body=(selected ~ /-sphere$/ ? "sphere" : "none")
}
$1=="APP_FILTER_CASE" {
    if (++receipt!=1 || $2!=selected || $3!=filter || $4!=axis || $5!=body || $6!=ranks)
        fail("unexpected selected case, filter, axis, body or rank count: " $0)
}
$1=="ECSIM" && $2=="spatial" && $3=="filter:" {
    if (++installed!=1 || $4!="filter=" filter || $5!="seam_axis=" axis)
        fail("unexpected production Configure receipt: " $0)
}
$1=="APP_RESIDUAL" {
    if ($2!=++solves || !number($3) || $3+0<0 || $3+0>1e-12) fail("residual: " $0)
}
$1=="APP_FILTER_RHS" || $1=="APP_FILTER_WORK" {
    if ($2!=++audit[$1] || !number($3) || !number($4) || $3+0<0 || $3+0>$4+0)
        fail("coupling audit: " $0)
    if ($1=="APP_FILTER_RHS" && (!number($5) || $5+0<=100*$4)) fail("unresolved planted fault: " $0)
}
$1=="APP_SPHERE" {
    if ($2!=samples++ || $3!~/^[1-9][0-9]*$/ || $4!~/^[0-9]+$/ || $5!~/^[0-9]+$/)
        fail("sphere count: " $0)
    if ($2==0 && ($4!=0 || $5!=0)) fail("nonzero initial contact count")
    if ($2==2 && ($4<1 || $5<1)) fail("missing contact from one or both species")
}
$1=="APP_COMPLETE" { if (++complete!=1 || $2!=2) fail("unexpected completion: " $0) }
END {
    expected=(filter=="off" ? 0 : 2)
    if (receipt!=1 || installed!=1 || solves!=2 || complete!=1 ||
        audit["APP_FILTER_RHS"]+0!=expected || audit["APP_FILTER_WORK"]+0!=expected ||
        samples+0!=(body=="sphere" ? 3 : 0))
        fail("incomplete or unexpected run, audit or sphere records")
    exit bad
}
