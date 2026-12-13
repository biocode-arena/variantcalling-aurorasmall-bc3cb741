// Candidate-only, fragment-aware base likelihoods.
struct SnpObservation {int id;uint8_t b,q,clip;};
#include "phase.hpp"
static vector<Call> call_snvs(const vector<Pile>& pile,int left,int start,int stop,const vector<int>& ids) {
    vector<int> positions;
    for(int p=start;p<stop;p++) {
        int rb=bcode(reference[p]);if(rb<0)continue;
        const auto&x=pile[p-left];int d=x.depth(),a=0;
        for(int b=0;b<4;b++)if(b!=rb)a=max(a,int(x.n[b]));
        if(d>=2&&((a>=2&&a>=d*.05)||(a>=1&&d<=16)))positions.push_back(p);
    }
    using Obs=SnpObservation;
    if(positions.empty())return {};
    vector<vector<Obs>> observations(positions.size());
    for(int id:ids) {
        const auto&r=reads[id];if(r.mq<3)continue;
        auto cursor=seek_cigar(r,positions.front());int rp=cursor.rp,qp=cursor.qp;
        auto it=lower_bound(positions.begin(),positions.end(),rp);
        for(size_t j=cursor.op;j<r.cigar.size();j++) {auto cig=r.cigar[j];
            if(it==positions.end())break;
            int op=cig&15,n=cig>>4;
            if(op==0||op==7||op==8) {
                while(it!=positions.end()&&*it<rp)it++;
                while(it!=positions.end()&&*it<rp+n) {
                    int q=qp+*it-rp,bq=r.qual(q);
                    if(bq>=6&&q>=r.clipleft+2&&q<(int)r.seq.size()-r.clipright-2) {
                        bool clip=(r.clipleft>=15&&q-r.clipleft<35)||(r.clipright>=15&&(int)r.seq.size()-r.clipright-q<35);
                        observations[it-positions.begin()].push_back({id,uint8_t((unsigned char)r.seq[q]&3),uint8_t(bq),uint8_t(clip)});
                    }
                    it++;
                }
                rp+=n;qp+=n;
            } else if(op==1||op==4)qp+=n;else if(op==2||op==3)rp+=n;
        }
    }
    vector<Call> calls;
    for(size_t k=0;k<positions.size();k++) {
        int p=positions[k],rb=bcode(reference[p]);
        unordered_map<uint64_t,Obs> fragments;
        for(auto ob:observations[k]) {
            auto name=reads[ob.id].name;auto it=fragments.find(name);
            if(it==fragments.end())fragments.emplace(name,ob);
            else if(ob.b==it->second.b) {if(ob.q>it->second.q)it->second=ob;}
            else if(ob.q>it->second.q) {ob.q-=it->second.q;it->second=ob;}
            else it->second.q-=ob.q;
        }
        array<int,4> ad{},hq{},fw{},allfw{},cl{},mq{},hqmq{};
        for(auto&[name,ob]:fragments) {
            if(ob.q<6)continue;
            auto&r=reads[ob.id];ad[ob.b]++;mq[ob.b]+=r.mq;allfw[ob.b]+=!(r.flag&16);
            if(ob.q>=13){hq[ob.b]++;hqmq[ob.b]+=r.mq;fw[ob.b]+=!(r.flag&16);cl[ob.b]+=ob.clip;}
        }
        int dp=accumulate(ad.begin(),ad.end(),0);if(dp<3)continue;
        double bestmq=0;for(int b=0;b<4;b++)if(hq[b]>=3)bestmq=max(bestmq,double(hqmq[b])/hq[b]);
        array<array<double,4>,4> ll{};
        for(int a=0;a<4;a++)for(int b=a;b<4;b++)ll[a][b]=a==rb&&b==rb?0:log(.001*(a==b?.5:1.));
        for(auto&[name,ob]:fragments) {
            if(ob.q<6)continue;
            const auto&r=reads[ob.id];double mapq=r.mq;
            if(mapq<30&&bestmq-mapq>25)mapq-=max(0.,bestmq-40)*.75;
            double bq=min(40,int(ob.q));if(ob.clip)bq=min(bq,12.);
            double base_error=pow(10.,-bq/10.);if(platform==0&&bq<20)base_error=min(.7,base_error*3);
            double error=1-(1-base_error)*(1-pow(10.,-max(1.,mapq)/10.));
            error=max(platform==2?.015:platform==1?.002:.001,error);error=min(.74,error);
            array<double,4> pr;
            for(int a=0;a<4;a++) {
                double e=max(error,a==rb?0.0:(platform==2?.06:.025));
                pr[a]=ob.b==a?1-e:e/3;
            }
            for(int a=0;a<4;a++)for(int b=a;b<4;b++)ll[a][b]+=log((pr[a]+pr[b])*.5);
        }
        vector<tuple<double,int,int>> gl;for(int a=0;a<4;a++)for(int b=a;b<4;b++)gl.emplace_back(ll[a][b],a,b);
        sort(gl.rbegin(),gl.rend());int a=get<1>(gl[0]),b=get<2>(gl[0]);if(a==rb&&b==rb)continue;
        double qual=(get<0>(gl[0])-ll[rb][rb])*4.3429448;
        int gq=min(99,int((get<0>(gl[0])-get<0>(gl[1]))*4.3429448));
        if(qual<(dp>12?10:8))continue;
        vector<int> al;for(int x:{a,b})if(x!=rb&&find(al.begin(),al.end(),x)==al.end())al.push_back(x);
        bool ok=true;
        for(int x:al) {
            if(ad[x]<2||hq[x]<1||ad[x]<dp*.12||mq[x]<ad[x]*8)ok=false;
            double sp=strand_p(fw[x],hq[x]-fw[x],fw[rb],hq[rb]-fw[rb]);
            if(hq[rb]>=3&&sp<.1&&cl[x]*2>=hq[x])ok=false;
            if(hq[rb]>=5&&sp<1e-5)ok=false;
            if(platform==0&&hq[x]*2<ad[x]&&strand_p(allfw[x],ad[x]-allfw[x],allfw[rb],ad[rb]-allfw[rb])<.001)ok=false;
            if(platform==0&&dp>15&&hq[x]<=2&&qual<15)ok=false;
        }
        if(!ok)continue;
        Call c;c.pos=p;c.ref=reference.substr(p,1);c.dp=dp;c.gq=gq;c.qual=min(999.,qual);c.ad.push_back(ad[rb]);
        for(int x:al){c.alts.push_back(string(1,bases[x]));c.ad.push_back(ad[x]);}
        auto idx=[&](int x){return x==rb?0:int(find(al.begin(),al.end(),x)-al.begin())+1;};
        c.g1=min(idx(a),idx(b));c.g2=max(idx(a),idx(b));calls.push_back(move(c));
    }
    return phase_snvs(positions,observations,calls);
}
