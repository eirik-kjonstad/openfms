# Record each trajectory's method changes and first SCC restart after a switch.
# Repeated requests at a given geometry depend on the LibNDI version.
$3 == "CC" || $3 == "SCC" {
    if (method[$1] != $3) {
        print $1, $2 + 0, $3, $4, $5, $6, $7
        method[$1] = $3
        restarted[$1] = 0
    }
    if ($5 == "T" && !restarted[$1]) {
        print $1, $2 + 0, "restart", $6, $7
        restarted[$1] = 1
    }
}
