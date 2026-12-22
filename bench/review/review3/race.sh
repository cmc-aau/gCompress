# readers of an archive whose appends fail (file-size limit) or cut off a stale tail
G=$1; cp c.gcz q.gcz; L=$(stat -c %s q.gcz); K=$(( L/1024 + 8 ))
python3 - $G $L <<'P' &
import subprocess,resource,sys,time
G,L=sys.argv[1],int(sys.argv[2]); t=time.time()
while time.time()-t<12:
    subprocess.call([G,'-q','-t','1','append','q.gcz','-g','g3'],stderr=subprocess.DEVNULL,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_FSIZE,(L+9000,L+9000)),restore_signals=False)
P
P=$!; n=0; e=0; while kill -0 $P 2>/dev/null; do n=$((n+1)); $G -q -t 1 list q.gcz >/dev/null 2>err || { e=$((e+1)); cp err err1; }; done; echo "$e of $n reads failed"; cat err1 2>/dev/null; rm -f err1
