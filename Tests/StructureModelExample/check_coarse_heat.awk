# Checks the "structure coarse heat source:" lines ERF prints with erf.v > 0: the integral of the
# heat source restricted onto a coarser level (rho theta, kg K/s) must equal the integral of the
# model's source on its own level to tol (relative). With -v heat=<value> the integral on the
# model's level must also equal that value to tol. It fails when there is no such line or no heat.
#   awk -v tol=1e-12 [-v heat=1.0e6] -f check_coarse_heat.awk run.log
/^structure coarse heat source: level / {
    n++
    lev_total = $9; model_total = $14
    scale = (model_total < 0) ? -model_total : model_total
    if (scale == 0) { zero++; next }
    diff = lev_total - model_total; if (diff < 0) diff = -diff
    if (diff > tol * scale) { bad++; print "heat differs: " $0 }
    if (heat != "") {
        diff = model_total - heat; if (diff < 0) diff = -diff
        if (diff > tol * scale) { bad++; print "model heat is not " heat ": " $0 }
    }
}
END {
    print n " coarse heat lines, " bad + 0 " differ, " zero + 0 " without heat"
    exit !(n > 0 && bad == 0 && zero == 0)
}
