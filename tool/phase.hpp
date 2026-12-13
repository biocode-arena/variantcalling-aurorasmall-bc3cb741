// Conditional two-site likelihoods use a nearby confident heterozygote as a read tag.
static vector<Call> phase_snvs(const vector<int>& positions,const vector<vector<SnpObservation>>& observations,
                               const vector<Call>& initial) {
    using Obs=SnpObservation;
    auto collect=[](const vector<Obs>& obs) {
        unordered_map<uint64_t,Obs> out;
        for(auto ob:obs){uint64_t name=reads[ob.id].name;auto it=out.find(name);if(it==out.end())out.emplace(name,ob);else if(ob.b==it->second.b){if(ob.q>it->second.q)it->second=ob;}else if(ob.q>it->second.q){ob.q-=it->second.q;it->second=ob;}else it->second.q-=ob.q;}
        return out;
    };
    struct Anchor {int pos;unordered_map<uint64_t,pair<int,double>> tags;};
    vector<Anchor> anchors;
    for(auto&c:initial)if(c.g1==0&&c.g2==1&&c.alts.size()==1&&c.gq>=25&&c.dp>=6) {
        int k=lower_bound(positions.begin(),positions.end(),c.pos)-positions.begin();
        if(k==(int)positions.size()||positions[k]!=c.pos)continue;
        int rb=bcode(c.ref[0]),ab=bcode(c.alts[0][0]);Anchor a;a.pos=c.pos;
        for(auto&[name,ob]:collect(observations[k]))if(ob.q>=20&&reads[ob.id].mq>=20&&!ob.clip&&(ob.b==rb||ob.b==ab)) {
            double e=max(.001,pow(10.,-min(int(ob.q),int(reads[ob.id].mq))/10.));a.tags[name]={ob.b==ab,e};
        }
        anchors.push_back(move(a));
    }
    map<int,Call> calls;for(auto&c:initial)calls[c.pos]=c;
    int distance=platform?1000:500;
    for(size_t k=0;k<positions.size();k++) {
        int p=positions[k],rb=bcode(reference[p]);auto old=calls.find(p);
        if(old!=calls.end()&&old->second.gq>=25)continue;
        if(old==calls.end()&&observations[k].size()>18)continue;
        auto frags=collect(observations[k]);if(frags.size()<3)continue;
        int chosen=-1,shared=2,bestdist=distance+1;
        auto first=lower_bound(anchors.begin(),anchors.end(),p-distance,[](const Anchor&a,int x){return a.pos<x;});
        for(auto it=first;it!=anchors.end()&&it->pos<=p+distance;it++) {
            if(it->pos==p)continue;
            int n=0;
            for(auto&[name,ob]:frags)if(ob.q>=13&&it->tags.count(name))n++;
            if(n>shared||(n==shared&&n>=3&&abs(it->pos-p)<bestdist)){shared=n;chosen=it-anchors.begin();bestdist=abs(it->pos-p);}
        }
        if(chosen<0)continue;
        auto&anchor=anchors[chosen];
        array<int,4> ad{},hq{},fw{},allfw{},cl{},mq{};int dp=0;double bestmq=0;
        for(auto&[name,ob]:frags)if(ob.q>=6){int b=ob.b;auto&r=reads[ob.id];ad[b]++;mq[b]+=r.mq;dp++;allfw[b]+=!(r.flag&16);if(ob.q>=13){hq[b]++;fw[b]+=!(r.flag&16);cl[b]+=ob.clip;}}
        for(int b=0;b<4;b++)if(ad[b]>=3)bestmq=max(bestmq,double(mq[b])/ad[b]);
        array<array<double,4>,4> ll{};
        for(auto&[name,ob]:frags) {
            if(ob.q<6)continue;
            auto&r=reads[ob.id];auto tag=anchor.tags.find(name);bool tagged=tag!=anchor.tags.end();
            double mapq=r.mq;if(mapq<30&&bestmq-mapq>25)mapq-=max(0.,bestmq-40)*.75;
            double q=min(40,int(ob.q));if(ob.clip)q=min(q,12.);
            double be=pow(10.,-q/10.);if(platform==0&&q<20)be=min(.7,be*3);
            double error=1-(1-be)*(1-pow(10.,-max(1.,mapq)/10.));
            error=max(platform==2?.015:platform==1?.002:(tagged?.0002:.001),error);error=min(.74,error);
            array<double,4> pr;
            for(int b=0;b<4;b++){double e=max(error,b==rb?0.:(platform==2?.06:.025));pr[b]=ob.b==b?1-e:e/3;}
            for(int a=0;a<4;a++)for(int b=0;b<4;b++) {
                double prob=(pr[a]+pr[b])*.5;
                if(tagged){int t=tag->second.first;double e=tag->second.second;prob=(1-e)*pr[t?b:a]+e*pr[t?a:b];}
                ll[a][b]+=log(prob);
            }
        }
        vector<tuple<double,int,int>> gl;
        for(int a=0;a<4;a++)for(int b=a;b<4;b++) {
            double l=ll[a][b];if(a!=b){double x=max(ll[a][b],ll[b][a]);l=x+log(exp(ll[a][b]-x)+exp(ll[b][a]-x))-.69314718056;}
            l+=a==rb&&b==rb?0:log(.001*(a==b?.5:1.));gl.emplace_back(l,a,b);
        }
        sort(gl.rbegin(),gl.rend());int a=get<1>(gl[0]),b=get<2>(gl[0]);
        int gq=min(99,int((get<0>(gl[0])-get<0>(gl[1]))*4.3429448));
        if(a==rb&&b==rb){if(old!=calls.end()&&gq>=10&&old->second.gq<15)calls.erase(old);continue;}
        double qual=(get<0>(gl[0])-ll[rb][rb])*4.3429448;if(qual<8||gq<3)continue;
        vector<int> al;for(int x:{a,b})if(x!=rb&&find(al.begin(),al.end(),x)==al.end())al.push_back(x);
        bool ok=true;
        for(int x:al) {
            if(ad[x]<1||hq[x]<1||ad[x]<dp*.06||mq[x]<ad[x]*10)ok=false;
            if(ad[x]==1) {
                bool strong=false;for(auto&[name,ob]:frags)if(ob.b==x&&ob.q>=30&&reads[ob.id].mq>=40&&!ob.clip&&anchor.tags.count(name))strong=true;
                if(!strong||dp>15)ok=false;
            }
            double sp=strand_p(fw[x],hq[x]-fw[x],fw[rb],hq[rb]-fw[rb]);
            if(hq[rb]>=3&&sp<.1&&cl[x]*2>=hq[x])ok=false;
            if(hq[rb]>=5&&sp<1e-5)ok=false;
            if(platform==0&&hq[x]*2<ad[x]&&strand_p(allfw[x],ad[x]-allfw[x],allfw[rb],ad[rb]-allfw[rb])<.001)ok=false;
        }
        if(!ok)continue;
        Call c;c.pos=p;c.ref=reference.substr(p,1);c.dp=dp;c.gq=gq;c.qual=min(999.,qual);c.ad={ad[rb]};
        for(int x:al){c.alts.push_back(string(1,bases[x]));c.ad.push_back(ad[x]);}
        auto idx=[&](int x){return x==rb?0:int(find(al.begin(),al.end(),x)-al.begin())+1;};c.g1=min(idx(a),idx(b));c.g2=max(idx(a),idx(b));
        c.info="TA="+to_string(anchor.pos+1);calls[p]=move(c);
    }
    vector<Call> result;for(auto&[p,c]:calls)result.push_back(move(c));return result;
}
