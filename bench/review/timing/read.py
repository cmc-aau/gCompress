from bench import *
P=V[1:]; G=V[2:]
def o(op,vs,cmd,**k): return dict(op=op,vs=vs,cmd=cmd,**k)
cheap=[o('list all R232',P,'{b} list P.gcz'),
 o('list 1 genome',P,'{b} list P.gcz --genome GCF_030687295.1'),
 o('taxa genus',P,'{b} taxa P.gcz -r g'),
 o('info',P,'{b} info P.gcz'), o('stats',P,'{b} stats P.gcz'),
 o('get 1, front of pack',P,'{b} extract P.gcz --genome GCF_030687295.1 -c'),
 o('get 1, end of pack',P,'{b} extract P.gcz --genome GCF_963899335.1 -c'),
 o('region',P,"{b} extract P.gcz --genome GCF_030687295.1 --null"),
 o('proteins of 1 genome',G,'{b} extract G.gcz --genome GCF_963899335.1 --files proteins -c'),
 o('sql group by genus',G,'{b} sql G.gcz "SELECT genus,count(*) n FROM genomes GROUP BY genus ORDER BY n DESC"')]
heavy=[o('200 random genomes',P,'{b} extract P.gcz --list l200.txt --null -t 32'),
 o('genus Helicobacter to files',P,'{b} extract P.gcz --taxon g__Helicobacter -O out -t 32',setup='rm -rf ./out'),
 o('genus Helicobacter to pipe',P,'{b} extract P.gcz --taxon g__Helicobacter -c -t 32 | cat'),
 o('genus Helicobacter gzip',P,'{b} extract P.gcz --taxon g__Helicobacter -c --gzip 6 -t 32'),
 o('14,539 genomes, no output',P,'{b} extract P.gcz --list bulk.txt --null -t 32'),
 o('verify 14,539 genomes',P,'{b} verify VP.gcz -t 32'),
 o('verify 14,539 with genes',G,'{b} verify VG.gcz -t 32'),
 o('proteins of 14,539',G,'{b} extract G.gcz --list bulk.txt --files proteins --null -t 32'),
 o('own archive: extract all',V,'{b} extract own.{v}.gcz --all --null -t 32'),
 o('own archive: verify',V,'{b} verify own.{v}.gcz -t 32'),
 o('subset by taxon',P,'{b} subset P.gcz --taxon g__Helicobacter -o sub.gcz -f -t 32')]
go(heavy,3); go(cheap,7)
import shutil; shutil.rmtree('out',True)
show([x['op'] for x in cheap+heavy])
