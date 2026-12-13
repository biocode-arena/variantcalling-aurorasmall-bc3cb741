// Local haplotype construction and diploid inference. Included after the core types.
struct HapAlignment {
    vector<char> aligned;
    vector<string> after;
    vector<pair<int,int>> changes;
};

static bool partial_slice(const Read&r,int left,int right,int& q0,int& q1,bool& fl,bool& fr) {
    auto cursor=seek_cigar(r,left);int rp=cursor.rp,qp=cursor.qp,first=-1,last=-1;q0=q1=-1;
    for(size_t j=cursor.op;j<r.cigar.size();j++) {auto c=r.cigar[j];
        int op=c&15,n=c>>4;
        if(op==0||op==7||op==8) {
            int s=max(rp,left),e=min(rp+n,right);
            if(s<e) {if(q0<0){q0=qp+s-rp;first=s;}q1=qp+e-rp;last=e;}
            rp+=n;qp+=n;
        }else if(op==1||op==4)qp+=n;else if(op==2||op==3)rp+=n;
        if(rp>=right)break;
    }
    fl=first>left;fr=last<right;
    if(platform==0&&q0>=0&&q1>q0) {
        if(fl&&r.clipleft>=8&&q0==r.clipleft){int n=min(60,r.clipleft),qs=0;for(int q=q0-n;q<q0;q++)qs+=r.qual(q);if(qs>=18*n)q0-=n;}
        if(fr&&r.clipright>=8&&q1==int(r.seq.size())-r.clipright){int n=min(60,r.clipright),qs=0;for(int q=q1;q<q1+n;q++)qs+=r.qual(q);if(qs>=18*n)q1+=n;}
    }
    return q0>=0&&q1-q0>=10;
}

static HapAlignment describe_haplotype(const string& ref,const string& hap) {
    int n=ref.size(),m=hap.size(),width=m+1;
    const int inf=1000000,go=5,ge=1,mm=5;
    vector<array<int,3>> dp((n+1)*(m+1),{inf,inf,inf});
    vector<array<uint8_t,3>> trace(dp.size());
    dp[0][0]=0;
    auto best_state=[](const array<int,3>& x){return int(min_element(x.begin(),x.end())-x.begin());};
    for(int i=0;i<=n;i++)for(int j=0;j<=m;j++) {
        if(i==0&&j==0)continue;
        int k=i*width+j;
        if(i&&j) {
            int prev=(i-1)*width+j-1,s=best_state(dp[prev]);
            dp[k][0]=dp[prev][s]+(ref[i-1]==hap[j-1]?0:mm);trace[k][0]=s;
        }
        if(i) {
            int prev=(i-1)*width+j;array<int,3> scores{dp[prev][0]+go,dp[prev][1]+ge,dp[prev][2]+go};
            int s=best_state(scores);dp[k][1]=scores[s];trace[k][1]=s;
        }
        if(j) {
            int prev=i*width+j-1;array<int,3> scores{dp[prev][0]+go,dp[prev][1]+go,dp[prev][2]+ge};
            int s=best_state(scores);dp[k][2]=scores[s];trace[k][2]=s;
        }
    }
    int i=n,j=m,state=best_state(dp[n*width+m]);string ops;
    while(i||j) {
        int old=state;state=trace[i*width+j][state];
        ops.push_back(old==0?'M':old==1?'D':'I');
        if(old!=2)i--;
        if(old!=1)j--;
    }
    reverse(ops.begin(),ops.end());HapAlignment out;
    out.aligned.resize(n);out.after.resize(n);i=j=0;
    for(size_t k=0;k<ops.size();) {
        char op=ops[k];size_t end=k+1;while(end<ops.size()&&ops[end]==op)end++;
        int len=end-k;
        if(op=='M') {
            for(int x=0;x<len;x++,i++,j++) {out.aligned[i]=hap[j];if(ref[i]!=hap[j])out.changes.emplace_back(i,i+1);}
        } else if(op=='D') {
            out.changes.emplace_back(max(0,i-1),i+len);i+=len;
        } else {
            if(i>0)out.after[i-1]+=hap.substr(j,len);
            out.changes.emplace_back(max(0,i-1),max(1,i));j+=len;
        }
        k=end;
    }
    return out;
}

static void add_insertion_consensus(map<Variant,IndelEvidence>& indels) {
    map<pair<int,int>,vector<Variant>> groups;
    for(auto&[v,ev]:indels)if(v.ref.size()==1&&v.alt.size()>=6&&v.alt.size()<=101)groups[{v.pos,int(v.alt.size())}].push_back(v);
    for(auto&[key,vs]:groups) {
        if(vs.size()<2||vs.size()>64)continue;
        int total=0;for(auto&v:vs)total+=indels.at(v).ids.size();if(total<3)continue;
        int seed=0;double score=1e100;
        for(int i=0;i<(int)vs.size();i++){double cost=0;for(auto&v:vs){int d=0;for(size_t k=1;k<v.alt.size();k++)d+=v.alt[k]!=vs[i].alt[k];cost+=d*indels.at(v).ids.size();}if(cost<score){score=cost;seed=i;}}
        string backbone=vs[seed].alt.substr(1);int n=backbone.size(),used=0;
        vector<array<int,5>> counts(n);vector<map<string,int>> inserts(n);vector<int> ids;
        for(auto&v:vs) {
            string allele=v.alt.substr(1);int dist=0;for(int j=0;j<n;j++)dist+=allele[j]!=backbone[j];
            if(dist>max(3,int(n*.3)))continue;
            auto alignment=describe_haplotype(backbone,allele);auto&ev=indels.at(v);int w=ev.ids.size();used+=w;
            for(int j=0;j<n;j++){int b=alignment.aligned[j]?bcode(alignment.aligned[j]):4;if(b<0)b=4;counts[j][b]+=w;inserts[j][alignment.after[j]]+=w;}
            ids.insert(ids.end(),ev.ids.begin(),ev.ids.end());
        }
        if(used<3)continue;
        string consensus;
        for(int j=0;j<n;j++) {
            int best=max_element(counts[j].begin(),counts[j].end())-counts[j].begin();if(best<4)consensus+=bases[best];
            string add;int weight=0;for(auto&[x,c]:inserts[j])if(c>weight){weight=c;add=x;}
            if(weight*2>used)consensus+=add;
        }
        if((int)consensus.size()!=n){consensus.clear();for(int j=0;j<n;j++){array<int,4> counts_{};for(auto&v:vs){int b=bcode(v.alt[j+1]);if(b>=0)counts_[b]+=indels.at(v).ids.size();}consensus+=bases[max_element(counts_.begin(),counts_.end())-counts_.begin()];}}
        if(consensus.empty()||consensus.size()>100)continue;
        auto v=normalize(key.first,reference.substr(key.first,1),reference.substr(key.first,1)+consensus);
        auto&ev=indels[v];ev.ids.insert(ev.ids.end(),ids.begin(),ids.end());sort(ev.ids.begin(),ev.ids.end());ev.ids.erase(unique(ev.ids.begin(),ev.ids.end()),ev.ids.end());ev.consensus=true;ev.fw=ev.mq=0;
        for(int id:ev.ids){ev.fw+=!(reads[id].flag&16);ev.mq+=reads[id].mq;}
    }
}

static vector<Call> emit_haplotypes(int left,const string& ref,const string& h1,const string& h2,
                                   int d1,int d2,int dref,int dp,int gq,double qual,int rep) {
    auto a=describe_haplotype(ref,h1),b=describe_haplotype(ref,h2);
    vector<pair<int,int>> changes=a.changes;changes.insert(changes.end(),b.changes.begin(),b.changes.end());
    sort(changes.begin(),changes.end());vector<pair<int,int>> regions;
    for(auto x:changes) {
        if(!regions.empty()&&x.first<regions.back().second)regions.back().second=max(regions.back().second,x.second);
        else regions.push_back(x);
    }
    vector<Call> result;
    auto extract=[](const HapAlignment& h,int s,int e){string x;for(int k=s;k<e;k++){if(h.aligned[k])x+=h.aligned[k];x+=h.after[k];}return x;};
    for(auto [s,e]:regions) {
        string rr=ref.substr(s,e-s),aa=extract(a,s,e),bb=extract(b,s,e);
        if(aa.empty()||bb.empty())continue;
        vector<string> alleles{rr};vector<int> ad{0};
        auto add=[&](const string& x,int depth){auto it=find(alleles.begin(),alleles.end(),x);int idx=it-alleles.begin();if(it==alleles.end()){alleles.push_back(x);ad.push_back(0);}ad[idx]+=depth;return idx;};
        int g1=add(aa,d1),g2=add(bb,d2);if(g1==0&&g2==0)continue;
        if(g1!=0&&g2!=0)ad[0]=dref;
        int p=left+s;
        while(alleles[0].size()>1&&all_of(alleles.begin()+1,alleles.end(),[&](const string&x){return x.size()>1&&x.back()==alleles[0].back();}))for(auto&x:alleles)x.pop_back();
        while(alleles[0].size()>1&&all_of(alleles.begin()+1,alleles.end(),[&](const string&x){return x.size()>1&&x.front()==alleles[0].front();})){for(auto&x:alleles)x.erase(x.begin());p++;}
        if(any_of(alleles.begin()+1,alleles.end(),[&](const string&x){return abs(int(x.size())-int(alleles[0].size()))>100;}))continue;
        Call c{p,alleles[0],vector<string>(alleles.begin()+1,alleles.end()),min(g1,g2),max(g1,g2),dp,gq,min(999.,qual),ad,"RS="+to_string(rep)};
        c.local=true;result.push_back(move(c));
    }
    return result;
}

static vector<Call> joint_indels(const map<Variant,IndelEvidence>& indels,const vector<int>& ids,
                                int start,int stop,const vector<Call>& snvs,vector<pair<int,int>>& masks,
                                const vector<Pile>& pile,int pile_left) {
    vector<Variant> candidates;
    map<int,set<int>> gap_reads;
    if(platform==2)for(auto&[v,ev]:indels)for(int id:ev.ids)gap_reads[v.pos].insert(id);
    for(auto&[v,ev]:indels) {
        if(v.pos<start-250||v.pos>=stop+250||ev.mq<int(ev.ids.size())*10)continue;
        bool seed=ev.ids.size()>=2;
        int depth=pile[v.pos-pile_left].depth();
        if(platform==1)seed=ev.ids.size()>=size_t(max(2,int(ceil(depth*.07))));
        if(platform==2)seed=ev.ids.size()>=size_t(max(3,int(ceil(depth*.08))))&&gap_reads[v.pos].size()>=size_t(max(4,int(ceil(depth*.25))));
        if(platform==2&&ev.consensus&&ev.ids.size()>=size_t(max(4,int(ceil(depth*.12)))))seed=true;
        if(!seed&&platform==0&&ev.mq>=30&&pile[v.pos-pile_left].depth()<=12)seed=true;
        if(!seed&&platform==0&&ev.mq>=30){auto it=indels.lower_bound({v.pos-8,"",""});for(;it!=indels.end()&&it->first.pos<=v.pos+8;it++)if(it->second.ids.size()>=2){seed=true;break;}}
        if(!seed&&platform==0&&ev.mq>=30)for(auto&c:snvs)if(abs(c.pos-v.pos)<=30&&c.qual>=30){seed=true;break;}
        if(seed)candidates.push_back(v);
    }
    vector<Call> result;
    for(size_t ci=0;ci<candidates.size();) {
        size_t cj=ci+1;int p=candidates[ci].pos;
        int region_end=max(p+(int)candidates[ci].ref.size(),p+1+repeat_span(candidates[ci]));
        while(cj<candidates.size()) {
            auto&v=candidates[cj];int ve=max(v.pos+(int)v.ref.size(),v.pos+1+repeat_span(v));
            if(v.pos>max(p+30,region_end+3)||(v.pos>p&&max(region_end,ve)-p>180))break;
            region_end=max(region_end,ve);cj++;
        }
        vector<Variant> vs(candidates.begin()+ci,candidates.begin()+cj);ci=cj;
        if(p<start||p>=stop)continue;
        if(vs.size()>8) {
            stable_sort(vs.begin(),vs.end(),[&](const Variant&a,const Variant&b){return indels.at(a).ids.size()>indels.at(b).ids.size();});
            vs.resize(8);sort(vs.begin(),vs.end());
        }
        p=vs.front().pos;int end=p+1,rep=0;
        for(auto&v:vs){rep=max(rep,repeat_span(v));end=max(end,max(v.pos+(int)v.ref.size(),v.pos+1+repeat_span(v)));}
        double ref_error=platform==0?.0002:.003,alt_error=platform==0?.004:.015;
        if(platform==2) {
            int hp=0,alt_hp=0;
            for(auto&v:vs){string motif=v.ref.size()>v.alt.size()?v.ref.substr(1):v.alt.substr(1);if(motif.empty()||!all_of(motif.begin(),motif.end(),[&](char c){return c==motif[0];}))continue;
                int a=v.pos+1,b=a;while(a>0&&reference[a-1]==motif[0])a--;while(b<(int)reference.size()&&reference[b]==motif[0])b++;
                int n=b-a;hp=max(hp,n);alt_hp=max(alt_hp,max(0,n+int(v.alt.size())-int(v.ref.size())));
            }
            ref_error=min(.18,.02+.008*max(0,hp-3));alt_error=min(.25,.05+.01*max(0,alt_hp-4));
            if(rep>=12){ref_error=max(ref_error,.035);alt_error=max(alt_error,.07);}
        }
        int left=max(0,p-10),right=min((int)reference.size(),end+10);
        if(right-left>550)continue;
        string ref=reference.substr(left,right-left);
        vector<string> haps{ref};
        auto add_hap=[&](const string& h){if(h.size()>=10&&h.size()<=650&&find(haps.begin(),haps.end(),h)==haps.end())haps.push_back(h);};
        // Compatible combinations retain multiple nearby mutations on one chromosome.
        for(unsigned mask=1;mask<(1U<<vs.size())&&haps.size()<48;mask++) {
            if(__builtin_popcount(mask)>3)continue;
            if(platform&&__builtin_popcount(mask)>1){vector<int> common;bool first=true;for(size_t k=0;k<vs.size();k++)if(mask&(1U<<k)){auto&ids_=indels.at(vs[k]).ids;if(first){common=ids_;first=false;}else{vector<int> next;set_intersection(common.begin(),common.end(),ids_.begin(),ids_.end(),back_inserter(next));common=move(next);}}if(common.size()<2)continue;}
            int cursor=left;string h;bool ok=true;
            for(size_t k=0;k<vs.size();k++)if(mask&(1U<<k)) {
                auto&v=vs[k];if(v.pos<cursor){ok=false;break;}
                h+=reference.substr(cursor,v.pos-cursor);h+=v.alt;cursor=v.pos+v.ref.size();
            }
            if(ok){h+=reference.substr(cursor,right-cursor);add_hap(h);}
        }
        struct Slice {int id,q0,q1;bool fl,fr;};vector<Slice> slices;
        map<string,set<uint64_t>> observed;
        for(int id:ids) {
            const auto&r=reads[id];if(r.pos>=right-5)break;
            if(r.end<=left+5||r.mq<5)continue;
            int q0,q1;bool fl,fr;
            if(!partial_slice(r,left,right,q0,q1,fl,fr)||q1-q0>650)continue;
            slices.push_back({id,q0,q1,fl,fr});
            if(r.mq>=20&&!fl&&!fr) {
                string h;int qsum=0;bool clean=true;for(int q=q0;q<q1;q++){h+=r.base(q);qsum+=r.qual(q);if(r.qual(q)==0)clean=false;}
                if(clean&&qsum>20*(q1-q0))observed[h].insert(r.name);
            }
        }
        vector<pair<int,string>> seeds;for(auto&[h,names]:observed)if(names.size()>=2)seeds.emplace_back(names.size(),h);
        sort(seeds.rbegin(),seeds.rend());
        for(size_t k=0;k<min(size_t(12),seeds.size());k++)add_hap(seeds[k].second);
        // Known nearby SNPs supply backgrounds even if no two reads are error-free.
        vector<Call> nearby;
        for(auto&c:snvs)if(c.pos>=left&&c.pos<right&&c.alts.size()==1&&c.qual>=20)nearby.push_back(c);
        if(nearby.size()<=4) {
            size_t old=haps.size();
            for(unsigned sm=1;sm<(1U<<nearby.size())&&haps.size()<72;sm++) {
                vector<Variant> edits=vs;
                string back=ref;
                for(size_t k=0;k<nearby.size();k++)if(sm&(1U<<k))back[nearby[k].pos-left]=nearby[k].alts[0][0];
                add_hap(back);
                // Coordinate-preserving construction avoids changing inserted bases.
                for(size_t v=0;v<vs.size()&&haps.size()<72;v++) {
                    auto&x=vs[v];string h=back.substr(0,x.pos-left)+x.alt+back.substr(x.pos+x.ref.size()-left);add_hap(h);
                }
            }
            (void)old;
        }
        int nh=haps.size();if(nh<2||slices.size()<3)continue;
        int padding=platform==0?64:20;for(auto&v:vs)padding=max(padding,12+abs(int(v.ref.size())-int(v.alt.size())));
        padding=min(160,padding);string pre=reference.substr(max(0,left-padding),left-max(0,left-padding));
        string post=reference.substr(right,min(padding,int(reference.size())-right));
        array<vector<string>,4> padded;
        for(int mode=0;mode<4;mode++)for(auto&h:haps)padded[mode].push_back((mode&1?pre:"")+h+(mode&2?post:""));
        vector<int> ad(nh),fw(nh),mqsum(nh);
        unordered_map<uint64_t,pair<vector<double>,int>> fragments;
        for(auto&s:slices) {
            const auto&r=reads[s.id];vector<double> costs;
            for(auto&h:padded[int(s.fl)+2*int(s.fr)])costs.push_back(align_cost(r,s.q0,s.q1,h,s.fl,s.fr));
            double best=*min_element(costs.begin(),costs.end());
            if(best>max(70.0,(s.q1-s.q0)*(platform==2?3.0:1.0)))continue;
            vector<double> probs(nh);
            for(int k=0;k<nh;k++) {
                double e=k==0?ref_error:alt_error;
                e=max(e,pow(10.,-r.mq/10.));probs[k]=max(e,pow(10.,-(costs[k]-best)/10.));
            }
            auto it=fragments.find(r.name);
            if(it==fragments.end())fragments.emplace(r.name,make_pair(probs,s.id));
            else {
                double oldsep=*max_element(it->second.first.begin(),it->second.first.end())-*min_element(it->second.first.begin(),it->second.first.end());
                double sep=*max_element(probs.begin(),probs.end())-*min_element(probs.begin(),probs.end());
                if(sep>oldsep)it->second={probs,s.id};
            }
        }
        vector<vector<double>> evidence;
        for(auto&[name,obs]:fragments) {
            auto&pr=obs.first;const auto&r=reads[obs.second];vector<int> order(nh);iota(order.begin(),order.end(),0);
            sort(order.begin(),order.end(),[&](int a,int b){return pr[a]>pr[b];});
            if(pr[order[0]]>pr[order[1]]*2){ad[order[0]]++;fw[order[0]]+=!(r.flag&16);mqsum[order[0]]+=r.mq;}
            evidence.push_back(pr);
        }
        int dp=accumulate(ad.begin(),ad.end(),0);if(dp<3)continue;
        vector<tuple<double,int,int>> gl;
        for(int a=0;a<nh;a++)for(int b=a;b<nh;b++) {
            bool minor=platform==0&&a>0&&b>0&&a!=b&&haps[a].size()!=haps[b].size();
            if((a>0&&ad[a]<(minor?1:2))||(b>0&&ad[b]<(minor?1:2)))continue;
            double ll=a==0&&b==0?0:log(.0005*(a==b?.5:1));
            for(auto&pr:evidence)ll+=log((pr[a]+pr[b])*.5);
            gl.emplace_back(ll,a,b);
        }
        sort(gl.rbegin(),gl.rend());
        vector<tuple<double,int,int>> eligible;
        for(auto g:gl){int a=get<1>(g),b=get<2>(g);bool minor=platform==0&&a>0&&b>0&&a!=b&&haps[a].size()!=haps[b].size();bool valid=true;for(int x:{a,b})if(x>0&&ad[x]<(minor?1:2))valid=false;if(valid)eligible.push_back(g);}
        if(eligible.empty())continue;
        gl=move(eligible);int g1=get<1>(gl[0]),g2=get<2>(gl[0]);
        if(g1==0&&g2==0)continue;
        double lref=0;for(auto&pr:evidence)lref+=log(pr[0]);
        double qual=(get<0>(gl[0])-lref)*4.3429448;
        int gq=min(99,int((get<0>(gl[0])-get<0>(gl[1]))*4.3429448));
        if(getenv("AURORA_DEBUG")) {
            #pragma omp critical
            {cerr<<"JOINT "<<p+1<<" span="<<right-left<<" AD=";for(int k:ad)cerr<<k<<',';cerr<<" GT="<<g1<<'/'<<g2<<" QUAL="<<qual<<" GQ="<<gq<<" REF="<<ref<<" H1="<<haps[g1]<<" H2="<<haps[g2]<<'\n';}
        }
        if(qual<5)continue;
        bool ok=true;
        int min_support=g1>0&&g2>0&&g1!=g2&&haps[g1].size()!=haps[g2].size()&&gq>=3&&platform==0?1:2;
        for(int g:{g1,g2})if(g>0&& (ad[g]<min_support||ad[g]<dp*(platform==2?.20:.08)||mqsum[g]<ad[g]*10))ok=false;
        if(!ok)continue;
        auto calls=emit_haplotypes(left,ref,haps[g1],haps[g2],g1==g2?ad[g1]/2:ad[g1],g1==g2?ad[g1]-ad[g1]/2:ad[g2],ad[0],dp,gq,qual,rep);
        bool has_indel=false;for(auto&c:calls)for(auto&a:c.alts)if(a.size()!=c.ref.size())has_indel=true;
        if(!has_indel)continue;
        masks.emplace_back(left,right);
        for(auto&c:calls)result.push_back(move(c));
    }
    return result;
}
