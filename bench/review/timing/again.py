from bench import *
P=V[1:]; Q=['v04_prerev2','v06_preE17','v08_now']
go([dict(op='R 14,539 genomes, no output',vs=Q,cmd='{b} extract P.gcz --list bulk.txt --null -t 32'),dict(op='R verify 14,539 genomes',vs=Q,cmd='{b} verify VP.gcz -t 32')],6)
go([dict(op='R stats',vs=P,cmd='{b} stats VP.gcz'),dict(op='R subset by taxon',vs=P,setup='rm -f sub.gcz',cmd='{b} subset P.gcz --taxon g__Helicobacter -o sub.gcz'),dict(op='R region',vs=P,cmd='{b} extract P.gcz --region GCF_963899335.1')],5)
show(['R 14,539 genomes, no output','R verify 14,539 genomes','R stats','R subset by taxon','R region'])
