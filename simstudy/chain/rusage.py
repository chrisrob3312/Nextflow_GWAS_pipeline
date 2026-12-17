#!/usr/bin/env python3
"""rusage.py OUT CMD [ARG...]: run CMD, write its peak memory and CPU time to OUT in the lines chain/run_record.R reads
from GNU time -v. Used by chain/stage.sh only where /usr/bin/time is not installed. Exit status: CMD's."""
import resource
import subprocess
import sys

if len(sys.argv) < 3 or sys.argv[1] in ("-h", "--help"):
    sys.stderr.write(__doc__ + "\n")
    sys.exit(0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2)
rc = subprocess.call(sys.argv[2:])
r = resource.getrusage(resource.RUSAGE_CHILDREN)
with open(sys.argv[1], "w") as fh:
    fh.write("\tUser time (seconds): %.2f\n\tSystem time (seconds): %.2f\n\tMaximum resident set size (kbytes): %d\n" % (r.ru_utime, r.ru_stime, r.ru_maxrss))
sys.exit(rc if rc >= 0 else 128 - rc)
