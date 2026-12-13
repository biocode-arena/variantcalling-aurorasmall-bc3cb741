// Discover additional short-read gap candidates by extending high-quality clips.
static vector<Variant> rescue_clips(const Read&r) {
    vector<Variant> variants;
    if(platform!=0||r.mq<20||r.seq.size()>500||r.clipleft+r.clipright<8||
       int(r.seq.size())-r.clipleft-r.clipright<40)return variants;
    int clipq=0,clipn=0;
    for(int q=0;q<r.clipleft;q++){clipq+=r.qual(q);clipn++;}
    for(int q=int(r.seq.size())-r.clipright;q<(int)r.seq.size();q++){clipq+=r.qual(q);clipn++;}
    if(!clipn||clipq<20*clipn)return variants;
    int left=max(0,r.pos-r.clipleft-25),right=min(int(reference.size()),r.end+r.clipright+25);
    int q0=0,q1=r.seq.size();
    while(q0<r.clipleft&&r.qual(q0)<10)q0++;
    while(q1>int(r.seq.size())-r.clipright&&r.qual(q1-1)<10)q1--;
    int n=right-left,m=q1-q0,w=m+1;
    if(n>850||m<40)return variants;
    const int inf=1000000,go=25,ge=2;
    vector<array<int,3>> dp((n+1)*(m+1),{inf,inf,inf});
    vector<array<uint8_t,3>> trace(dp.size());
    auto best=[](const array<int,3>& a){return int(min_element(a.begin(),a.end())-a.begin());};
    for(int i=0;i<=n;i++)dp[i*w][0]=0;
    for(int i=0;i<=n;i++)for(int j=1;j<=m;j++) {
        int k=i*w+j;
        if(i) {
            int prev=(i-1)*w+j-1,s=best(dp[prev]);
            dp[k][0]=dp[prev][s]+(reference[left+i-1]==r.base(q0+j-1)?0:min(30,max(6,r.qual(q0+j-1))));trace[k][0]=s;
            prev=(i-1)*w+j;array<int,3> d{dp[prev][0]+go,dp[prev][1]+ge,dp[prev][2]+go};s=best(d);dp[k][1]=d[s];trace[k][1]=s;
        }
        int prev=i*w+j-1;array<int,3> d{dp[prev][0]+go,dp[prev][1]+go,dp[prev][2]+ge};int s=best(d);dp[k][2]=d[s];trace[k][2]=s;
    }
    int i=n,j=m,state=best(dp[n*w+m]);
    for(int x=0;x<n;x++){int s=best(dp[x*w+m]);if(dp[x*w+m][s]<dp[i*w+m][state]){i=x;state=s;}}
    string ops;
    while(j>0) {
        int old=state;state=trace[i*w+j][state];
        ops.push_back(old==0?(reference[left+i-1]==r.base(q0+j-1)?'M':'X'):old==1?'D':'I');
        if(old!=2)i--;
        if(old!=1)j--;
    }
    reverse(ops.begin(),ops.end());int rp=left+i,qp=q0,penalty=0,matched=0;
    for(char op:ops){if(op=='X')penalty+=min(30,r.qual(qp));if(op=='M')matched++;if(op!='D')qp++;}
    if(penalty>80||matched<35)return variants;
    qp=q0;
    for(size_t k=0;k<ops.size();) {
        char op=ops[k];size_t e=k+1;while(e<ops.size()&&ops[e]==op)e++;int len=e-k;
        if(op=='I'||op=='D') {
            int before=0,after=0;for(int z=int(k)-1;z>=0&&ops[z]=='M';z--)before++;
            for(size_t z=e;z<ops.size()&&ops[z]=='M';z++)after++;
            if(before>=4&&after>=4&&len<=100&&rp>0) {
                string rr=reference.substr(rp-1,op=='D'?len+1:1),aa=reference.substr(rp-1,1);bool ok=true;
                if(op=='I'){int qsum=0;for(int z=0;z<len;z++){aa+=r.base(qp+z);qsum+=r.qual(qp+z);}if(qsum<18*len)ok=false;}
                if(ok)variants.push_back(normalize(rp-1,rr,aa));
            }
        }
        if(op!='I')rp+=len;
        if(op!='D')qp+=len;
        k=e;
    }
    return variants;
}
