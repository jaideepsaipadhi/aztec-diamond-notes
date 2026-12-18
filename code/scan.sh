for x in $(seq 48 24 312); do for y in $(seq -24 24 264); do echo $x $y $(./f1big 600 24 $x $y $((-x)) $((-y)) < w.txt); done; done
