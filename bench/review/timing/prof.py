import re,subprocess,sys,time,collections
lab,n,cmd=sys.argv[1],int(sys.argv[2]),sys.argv[3]
p=subprocess.Popen(['bash','-c','exec '+cmd],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL); time.sleep(2.5); out=''
for i in range(n):
    if p.poll() is not None: break
    out+=subprocess.run(['gdb','-p',str(p.pid),'-batch','-ex','thread apply all bt 40'],capture_output=True,text=True).stdout; time.sleep(.5)
p.wait(); open('last.txt','w').write(out); c=collections.Counter(); f1=collections.Counter(); busy=idle=0
for t in re.split(r'\nThread \d+',out)[1:]:
    fr=[m[4:] for m in re.findall(r' at (\S+\.rs:\d+)\s*$',t,re.M) if m.startswith('src/')]
    top=re.search(r'^#0 .*?(?:in )?(\w+)',t,re.M)
    ours=[x for x in fr if re.match(r'(gseq|archive|genes|gff|fasta|pack|main|md5mb|catalog|dnagz|plan|table|sql)',x)]
    if re.search(r'futex_wait|epoll|poll \(|nanosleep|recv',t) : idle+=1; continue
    busy+=1
    leaf=ours[0].rsplit(':',1)[0] if ours else 'other/libc'
    stage=next((x for x in ours if re.match(r'(genes|gff|md5mb|fasta|gseq|dnagz|catalog)',x)),ours[0] if ours else 'other')
    c[stage.rsplit(':',1)[0]]+=1; f1[ours[0] if ours else 'other']+=1
print(f'== {lab}: busy {busy} idle {idle} samples'); print('  by file:',', '.join(f'{k} {100*v/max(1,busy):.0f}%' for k,v in c.most_common(9))); print('  hottest lines:',', '.join(f'{k} {100*v/max(1,busy):.0f}%' for k,v in f1.most_common(12)))
