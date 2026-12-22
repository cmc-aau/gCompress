import os
os.system('cp bin2/p? bin/')
from bench import *
import bench; bench.V=V+['p1','p2','p3']
W=['v08_now','p1','p2']
go([dict(op='Q append',vs=W,setup='cp half.v08_now.gcz y.{v}.gcz',cmd='{b} append y.{v}.gcz -g in/all.tsv -t 32'),
    dict(op='Q build',vs=['v08_now','p2'],cmd='{b} build -g in/all.tsv -o z.{v}.gcz -f -t 32')],2)
go([dict(op='Q verify with genes',vs=['v08_now','p3'],cmd='{b} verify VG.gcz -t 32'),dict(op='Q proteins',vs=['v08_now','p3'],cmd='{b} extract G.gcz --list bulk.txt --files proteins --null -t 32')],4)
show(['Q append','Q build','Q verify with genes','Q proteins'])
