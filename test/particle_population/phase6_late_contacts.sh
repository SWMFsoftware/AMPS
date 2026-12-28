#!/usr/bin/env bash
# Verify late OFF observer centre states and signed first-contact transfer.
# Four MPI ranks, C16, one physical interval, optional complete reference.
# The first physical state must carry nonzero prior collection. A file
# containing only the new impact charges could otherwise pass a one-step
# test even if the observer silently cleared the store at the cut.
set -euo pipefail
if (( $# == 0 )); then
    echo "usage: $0 ANCHOR_DIRECTORY [...]" >&2
    exit 2
fi
for b in "$@"; do
    late="$b/observer"
    full="$b/verification/observer"
    (
        cd "$late"
        sha256sum --quiet -c SHA256SUMS
    )
    if [[ -d "$full" ]]; then
        (
            cd "$full"
            sha256sum --quiet -c SHA256SUMS
        )
    fi
    read -r rank start end < <(tail -n 1 "$late"/population_window_v1-r0.tsv)
    [[ "$rank" == 0 && $((start+1)) == "$end" ]]
    for r in 0 1 2 3; do
        [[ "$(tail -n 1 "$late"/population_window_v1-r$r.tsv)" == "$r"$'\t'"$start"$'\t'"$end" ]]
        if [[ -d "$full" ]]; then
            # The rebased marker IDs are local to this new window.
            # Preserve physical event order, geometry, velocities and
            # tap weights in the comparison, removing only clock/IDs.
            for s in 0 1; do
                cmp "$late/population_cells_v1-r$r-s$s.tsv" "$full/population_cells_v1-r$r-s$((start+s)).tsv"
            done
            diff <(awk 'NR>1' "$late/population_contact_v1-r$r.tsv" | cut -f3-) \
                 <(awk -v e="$end" '$1==e' "$full/population_contact_v1-r$r.tsv" | cut -f3-)
            diff <(awk 'NR>1' "$late/population_transport_v1-r$r.tsv" | cut -f3-11,13-) \
                 <(awk -v e="$end" '$1==e' "$full/population_transport_v1-r$r.tsv" | cut -f3-11,13-)
        fi
    done
    # Use integer coordinates in units of 1/16 of the normalized length
    # to key all coarse and fine centres exactly. An impact is within
    # the fine patch and distributes q over the eight incident centres
    # by the product of 1-D linear hats of width 1/8. The gross sum of
    # magnitudes sets the tolerance, including nearly cancelling species.
    awk -v scope="$b" -v start="$start" -v end="$end" '
    function abs(x) {return x<0 ? -x : x}
    function key(x,y,z) {return 16*x ":" 16*y ":" 16*z}
    function need(x,why) {if (!x) {print "FAIL", why, FILENAME, FNR; failed=1; exit 1}}
    function compare(a,b,scale,why) {
        need(abs(a-b)<=2e-13*scale,why)
        if (scale && abs(a-b)/scale>peak) peak=abs(a-b)/scale
    }
    FILENAME ~ /stdout.log$/ {
        if ($1=="WIND_SPHERE_STEP" && $2==start) {ne-=$3; np-=$4}
        if ($1=="WIND_SPHERE_STEP" && $2==end) {ne+=$3; np+=$4}
        next
    }
    FNR==1 {next}
    FILENAME ~ /cells_v1-/ {
        h=$5; x=key($2+h/2,$3+h/2,$4+h/2)
        need(NF==17 && (h==0.125 || h==0.25),"C16 cell")
        if (FILENAME ~ /-s0.tsv$/) {
            need(!(x in prev),"unique initial centre"); prev[x]=$17*h*h*h
            if (prev[x]!=0) ++occupied
        } else {
            need((x in prev) && !(x in final),"unique final centre"); final[x]=$17*h*h*h
        }
        next
    }
    FILENAME ~ /transport_v1-/ {
        need(NF==16 && $1==1,"late event window")
        if ($3=="hit") {
            id=$12
            need(!(id in charge) && ($4==0 || $4==1) && $11>0,"unique incident ID")
            charge[id]=($4==1 ? 1 : -1)*$11
            hx[id]=$5; hy[id]=$6; hz[id]=$7
            if ($4==1) ++p; else ++e
        }
        next
    }
    FILENAME ~ /contact_v1-/ {
        id=$2; x=key($3,$4,$5)
        need(NF==6 && $1==1 && (id in charge) && (x in prev) && !seen[id,x]++,"late tap identity")
        a=1-8*abs($3-hx[id]); b=1-8*abs($4-hy[id]); c=1-8*abs($5-hz[id])
        need(a>0 && b>0 && c>0 && $6*charge[id]>0,"positive normalized CIC shape")
        compare(charge[id]*a*b*c,$6,abs(charge[id]),"pointwise CIC")
        credit[id]+=$6; delta[x]+=$6; gross[x]+=abs($6); ++taps
    }
    END {
        if (failed) exit 1
        need(occupied>0 && length(prev)==7680 && length(final)==7680,"complete signed state")
        need(p>0 && e>0 && p==np && e==ne,"trajectory count vs actual physical hits")
        for (id in charge) compare(credit[id],charge[id],abs(charge[id]),"tap partition")
        for (x in prev) compare(prev[x]+delta[x],final[x],abs(prev[x])+gross[x],"centre charge update")
        print "PASS",scope,"start",start,"end",end,"nonzero_initial_centres",occupied,"electrons",e,"ions",p,"taps",taps,"peak_error",peak
    }' "$late"/stdout.log "$late"/population_cells_v1-r*-s0.tsv "$late"/population_cells_v1-r*-s1.tsv \
       "$late"/population_transport_v1-r*.tsv "$late"/population_contact_v1-r*.tsv
done
