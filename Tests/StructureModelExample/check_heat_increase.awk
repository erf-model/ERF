# Reads the "TIME=" and " RHO THETA  =" lines ERF prints with erf.v = 1 and erf.sum_interval
# (every digit), and checks that the integral of rho theta grew from the first to the last line
# by heat times the time between them, to tol relative to that growth.
#   awk -v heat=1.0e6 -v tol=1e-9 -f check_heat_increase.awk run.log
/^TIME= / { t = $2 }
/^ RHO THETA  = / {
    n++
    if (n == 1) { t0 = t; r0 = $NF }
    t1 = t; r1 = $NF
}
END {
    expect = heat * (t1 - t0)
    d = r1 - r0; e = d - expect; if (e < 0) e = -e
    s = (expect < 0) ? -expect : expect
    print n + 0 " sums; rho theta grew by " d " from t = " t0 " to " t1 " s, expected " expect
    exit !(n > 1 && s > 0 && e <= tol * s)
}
