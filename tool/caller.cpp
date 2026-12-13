#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>
#include <omp.h>
using namespace std;

static string reference;
static int platform=0; // Illumina=0, HiFi=1, ONT=2.
static const char* bases="ACGT";
static int bcode(char c){ switch(c){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return -1;} }
static uint32_t u32(const char* p){uint32_t v;memcpy(&v,p,4);return v;}
static int32_t i32(const char* p){return (int32_t)u32(p);}
static void read_exact(void* p,size_t n){if(!cin.read((char*)p,n))throw runtime_error("Truncated BAM stream");}
static int32_t read_i32(){int32_t x;read_exact(&x,4);return x;}

struct Read {
    int pos,end,mate=-1; uint16_t flag; uint8_t mq; uint64_t name;
    uint32_t checkpoint_offset=0,checkpoint_count=0;
    vector<uint32_t> cigar; string seq;
    int clipleft=0,clipright=0;
    char base(int q)const{return qual(q)==0?'N':bases[(unsigned char)seq[q]&3];}
    int qual(int q)const{return (unsigned char)seq[q]>>2;}
};
static vector<Read> reads;
static vector<uint64_t> cigar_checkpoints;
struct CigarCursor {int rp,qp;size_t op;};
static CigarCursor seek_cigar(const Read&r,int position){
    if(!r.checkpoint_count)return {r.pos,0,0};
    auto first=cigar_checkpoints.begin()+r.checkpoint_offset,last=first+r.checkpoint_count;
    auto it=upper_bound(first,last,position,[](int p,uint64_t x){return uint32_t(p)<uint32_t(x>>32);});
    if(it!=first)--it;
    return {int(*it>>32),int(uint32_t(*it)),size_t(it-first)*32};
}

static void load_bam(){
    char magic[4];read_exact(magic,4);if(memcmp(magic,"BAM\1",4))throw runtime_error("Input is not BAM");
    int hl=read_i32();string h(hl,' ');read_exact(h.data(),hl);
    // Some supplied headers contain literal escaped tabs; accept both forms.
    for(size_t p=0;(p=h.find("\\t",p))!=string::npos;)h.replace(p,2,"\t");
    istringstream hs(h);string line;bool found=false;
    while(getline(hs,line)){if(line.rfind("@RG\t",0)!=0||found)continue;istringstream ls(line);string f;while(getline(ls,f,'\t'))if(f.rfind("PL:",0)==0){string p=f.substr(3);transform(p.begin(),p.end(),p.begin(),::toupper);platform=p=="PACBIO"?1:(p=="ONT"?2:0);found=true;break;}}
    int nr=read_i32(),target=-1;
    for(int j=0;j<nr;j++){int n=read_i32();string s(n,' ');read_exact(s.data(),n);read_i32();if(s==string("chr20\0",6))target=j;}
    if(target<0)throw runtime_error("No chr20 in BAM header");
    vector<char> buf;
    while(true){int32_t sz;if(!cin.read((char*)&sz,4))break;if(sz<32||sz>100000000)throw runtime_error("Invalid BAM record length");buf.resize(sz);read_exact(buf.data(),sz);const char* p=buf.data();
        int rid=i32(p),pos=i32(p+4),lseq=i32(p+16);uint32_t bn=u32(p+8),fn=u32(p+12);int flag=fn>>16,mq=(bn>>8)&255,nc=fn&65535,ln=bn&255;
        if(rid!=target||pos<0||(flag&(4|256|512|1024|2048))||mq<1||lseq<20)continue;
        if(32LL+ln+4LL*nc+(lseq+1)/2+lseq>sz)throw runtime_error("Malformed BAM alignment");
        Read r;r.pos=pos;r.flag=flag;r.mq=mq;r.mate=i32(p+20)==rid?i32(p+24):-1;r.name=1469598103934665603ULL;
        for(int k=0;k<ln-1;k++){r.name^=(unsigned char)p[32+k];r.name*=1099511628211ULL;}
        r.cigar.resize(nc);memcpy(r.cigar.data(),p+32+ln,4*nc);
        // BAM's long-CIGAR convention stores the real operations in CG:B:I.
        if(nc==2&&(r.cigar[0]&15)==4&&(r.cigar[0]>>4)==(uint32_t)lseq){
            size_t off=32+ln+4*nc+(lseq+1)/2+lseq;
            while(off+3<=buf.size()){char a=p[off],b=p[off+1],t=p[off+2];off+=3;size_t n=0;
                if(t=='A'||t=='c'||t=='C')n=1;else if(t=='s'||t=='S')n=2;else if(t=='i'||t=='I'||t=='f')n=4;else if(t=='d')n=8;
                else if(t=='Z'||t=='H'){while(off+n<buf.size()&&p[off+n])n++;n++;}
                else if(t=='B'&&off+5<=buf.size()){char st=p[off];uint32_t cnt=u32(p+off+1);int width=st=='c'||st=='C'?1:st=='s'||st=='S'?2:4;n=5ULL+width*(uint64_t)cnt;if(a=='C'&&b=='G'&&st=='I'&&off+n<=buf.size()){r.cigar.resize(cnt);memcpy(r.cigar.data(),p+off+5,4ULL*cnt);}}
                else break;
                if(n>buf.size()-off)break;
                off+=n;
            }
        }
        int64_t rend=pos;for(auto c:r.cigar)if((c&15)==0||(c&15)==2||(c&15)==3||(c&15)==7||(c&15)==8)rend+=c>>4;
        if(rend>int64_t(reference.size())||rend<=pos)continue;
        r.end=rend;
        if(r.cigar.size()>=64){r.checkpoint_offset=cigar_checkpoints.size();int rp=pos,qp=0;for(size_t j=0;j<r.cigar.size();j++){if(j%32==0){cigar_checkpoints.push_back((uint64_t(rp)<<32)|uint32_t(qp));r.checkpoint_count++;}auto c=r.cigar[j];int op=c&15,n=c>>4;if(op==0||op==7||op==8){rp+=n;qp+=n;}else if(op==1||op==4)qp+=n;else if(op==2||op==3)rp+=n;}}
        for(auto c:r.cigar){int op=c&15;if(op==5||op==6)continue;if(op==4)r.clipleft+=c>>4;else break;}
        for(auto it=r.cigar.rbegin();it!=r.cigar.rend();it++){int op=*it&15;if(op==5||op==6)continue;if(op==4)r.clipright+=*it>>4;else break;}
        const unsigned char* sq=(const unsigned char*)p+32+ln+4*nc;const unsigned char* qu=sq+(lseq+1)/2;
        r.seq.resize(lseq);for(int k=0;k<lseq;k++){int b=(sq[k/2]>>(k%2?0:4))&15;int v=b==1?0:b==2?1:b==4?2:b==8?3:-1;int q=qu[k]==255?30:min(63,int(qu[k]));r.seq[k]=v<0?0:(q<<2)|v;}
        reads.push_back(move(r));
    }
    cerr<<"Platform="<<(platform==0?"ILLUMINA":platform==1?"PACBIO":"ONT")<<" usable alignments="<<reads.size()<<"\n";
}

struct Variant {
    int pos;string ref,alt;
    bool operator<(const Variant& o)const{return tie(pos,ref,alt)<tie(o.pos,o.ref,o.alt);}
};
static Variant normalize(int pos,string ref,string alt){
    while(ref.size()>1&&alt.size()>1&&ref.back()==alt.back()){ref.pop_back();alt.pop_back();}
    if(ref.size()!=alt.size())while(pos>0&&ref.back()==alt.back()){
        ref.pop_back();alt.pop_back();ref.insert(ref.begin(),reference[--pos]);alt.insert(alt.begin(),reference[pos]);
    }
    while(ref.size()>1&&alt.size()>1&&ref[0]==alt[0]){pos++;ref.erase(ref.begin());alt.erase(alt.begin());}
    return {pos,move(ref),move(alt)};
}
struct Pile {
    array<uint16_t,4> n{};
    int depth()const{return accumulate(n.begin(),n.end(),0);}
};
struct IndelEvidence { vector<int> ids;int fw=0,mq=0;bool consensus=false; };
struct Call {
    int pos;string ref;vector<string> alts;int g1,g2,dp,gq;double qual;vector<int> ad;string info;
    bool local=false;
};
static int repeat_span(const Variant& v){
    int p=v.pos;string motif=v.ref.size()>v.alt.size()?v.ref.substr(1):v.alt.substr(1);if(motif.empty())return 0;
    int end=p+1;while(end<(int)reference.size()&&end-p<250&&reference[end]==motif[(end-p-1)%motif.size()])end++;
    return end-p-1;
}

// Quality-weighted affine global alignment of a short, reference-anchored slice.
static double align_cost(const Read&r,int q0,int q1,const string& hap,bool freeleft=false,bool freeright=false){
    const float inf=1e8;int n=q1-q0,m=hap.size();
    if((!freeleft&&!freeright&&abs(n-m)>160)||n>1000||m>1000)return inf;
    float go=platform==2?22:platform==1?30:35,ge=platform==2?5:platform==1?8:10;
    vector<float> prev(m+1),cur(m+1),del(m+1,inf);
    for(int j=1;j<=m;j++)prev[j]=freeleft?0:go+(j-1)*ge;
    for(int i=1;i<=n;i++){
        cur[0]=go+(i-1)*ge;float ins=inf;int q=q0+i-1;char b=r.base(q);float penalty=min(35,max(8,r.qual(q)));
        for(int j=1;j<=m;j++){
            del[j]=min(prev[j]+go,del[j]+ge);
            ins=min(cur[j-1]+go,ins+ge);
            cur[j]=min(prev[j-1]+(r.qual(q)==0||b==hap[j-1]?0:penalty),min(del[j],ins));
        }
        swap(cur,prev);
    }
    return freeright?*min_element(prev.begin(),prev.end()):prev[m];
}

#include "haplotype.hpp"

static double strand_p(int a,int b,int c,int d){
    int n=a+b+c+d,k=a+c,m=a+b;if(n==0)return 1;
    auto choose=[](int x,int y){return lgamma(x+1.)-lgamma(y+1.)-lgamma(x-y+1.);};
    double denom=choose(n,m),observed=choose(k,a)+choose(n-k,m-a)-denom,p=0;
    for(int x=max(0,m-(n-k));x<=min(k,m);x++){double lp=choose(k,x)+choose(n-k,m-x)-denom;if(lp<=observed+1e-8)p+=exp(lp);}
    return min(1.,p);
}

#include "snv.hpp"
#include "clips.hpp"

static vector<Call> process_window(int start,int stop,const vector<int>& ids,vector<pair<int,int>>& masks){
    int left=max(0,start-1000),right=min((int)reference.size(),stop+1000);vector<Pile> pile(right-left);map<Variant,IndelEvidence> indels;
    for(int id:ids){const auto&r=reads[id];if(r.mq<5)continue;auto cursor=seek_cigar(r,left);int rp=cursor.rp,qp=cursor.qp;
        for(size_t j=cursor.op;j<r.cigar.size();j++){auto cig=r.cigar[j];int op=cig&15,len=cig>>4;
            if(rp>right+1000)break;
            if(op==0||op==7||op==8){int lo=max(0,left-rp),hi=min(len,right-rp);
                for(int k=lo;k<hi;k++){int q=qp+k,b=(unsigned char)r.seq[q]&3,bq=r.qual(q);if(bq<13)continue;
                    if(q<r.clipleft+3||q>=int(r.seq.size())-r.clipright-3)continue;
                    auto&x=pile[rp+k-left];if(x.n[b]>=60000)continue;x.n[b]++;
                }rp+=len;qp+=len;
            }else if(op==1||op==2){
                if(rp>0&&len<=100&&qp>r.clipleft+3&&qp+3<int(r.seq.size())-r.clipright){
                    string rr=reference.substr(rp-1,op==2?len+1:1),aa=reference.substr(rp-1,1);
                    bool valid=true;int qsum=0;
                    if(op==1)for(int k=0;k<len;k++){aa.push_back(r.base(qp+k));qsum+=r.qual(qp+k);if(r.qual(qp+k)==0)valid=false;}
                    if(op==1&&qsum<8*len)valid=false;
                    if(valid){auto v=normalize(rp-1,rr,aa);if(v.pos>=left&&v.pos<right){auto&ev=indels[v];ev.ids.push_back(id);ev.fw+=!(r.flag&16);ev.mq+=r.mq;}}
                }if(op==1)qp+=len;else rp+=len;
            }else if(op==3)rp+=len;else if(op==4)qp+=len;
        }
        for(auto v:rescue_clips(r))if(v.pos>=left&&v.pos<right){auto&ev=indels[v];ev.ids.push_back(id);}
    }
    for(auto&[v,ev]:indels){sort(ev.ids.begin(),ev.ids.end());ev.ids.erase(unique(ev.ids.begin(),ev.ids.end()),ev.ids.end());ev.fw=ev.mq=0;for(int id:ev.ids){ev.fw+=!(reads[id].flag&16);ev.mq+=reads[id].mq;}}
    if(platform)add_insertion_consensus(indels);
    vector<Call> calls=call_snvs(pile,left,start,stop,ids);
    auto icalls=joint_indels(indels,ids,start,stop,calls,masks,pile,left);for(auto&c:icalls)calls.push_back(move(c));
    return calls;
}

int main(int argc,char**argv){try{
    if(argc!=4)throw runtime_error("Expected reference, output, threads");
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int threads=max(1,atoi(argv[3]));omp_set_num_threads(threads);
    ifstream fa(argv[1]);if(!fa)throw runtime_error("Cannot read FASTA");string line;bool take=false;reference.reserve(65000000);
    while(getline(fa,line)){if(line.empty())continue;if(line[0]=='>'){if(take)break;take=line.substr(1,5)=="chr20"&&(line.size()==6||isspace(line[6]));}else if(take)for(char c:line)if(!isspace(c))reference.push_back(toupper(c));}
    if(reference.empty())throw runtime_error("No chr20 in FASTA");
    load_bam();
    const int window=100000;int nw=(reference.size()+window-1)/window;vector<vector<int>> bins(nw);
    for(int i=0;i<(int)reads.size();i++){const auto&r=reads[i];int b=max(0,r.pos-1000)/window,e=min((int)reference.size()-1,r.end+1000)/window;for(int j=b;j<=e;j++)bins[j].push_back(i);}
    vector<vector<Call>> result(nw);vector<vector<pair<int,int>>> masks(nw);
    #pragma omp parallel for schedule(dynamic,1)
    for(int w=0;w<nw;w++)if(!bins[w].empty())result[w]=process_window(w*window,min((int)reference.size(),(w+1)*window),bins[w],masks[w]);
    vector<pair<int,int>> intervals;for(auto&v:masks)for(auto p:v)intervals.push_back(p);sort(intervals.begin(),intervals.end());vector<pair<int,int>> merged;
    for(auto p:intervals){if(!merged.empty()&&p.first<=merged.back().second)merged.back().second=max(merged.back().second,p.second);else merged.push_back(p);}
    vector<Call> calls;for(auto&v:result)for(auto&c:v){bool keep=true;if(!c.local){auto it=upper_bound(merged.begin(),merged.end(),make_pair(c.pos,INT32_MAX));if(it!=merged.begin()&&c.pos<prev(it)->second)keep=false;}if(keep)calls.push_back(move(c));}
    sort(calls.begin(),calls.end(),[](const Call&a,const Call&b){return tie(a.pos,a.ref,a.alts)<tie(b.pos,b.ref,b.alts);});
    calls.erase(unique(calls.begin(),calls.end(),[](const Call&a,const Call&b){return a.pos==b.pos&&a.ref==b.ref&&a.alts==b.alts&&a.g1==b.g1&&a.g2==b.g2;}),calls.end());
    ofstream out(argv[2]);if(!out)throw runtime_error("Cannot write output");
    out<<"##fileformat=VCFv4.2\n##source=AuroraSmall-0.1.0\n##contig=<ID=chr20,length="<<reference.size()<<">\n"
       <<"##FILTER=<ID=NoCall,Description=\"No confidently supported variant\">\n"
       <<"##INFO=<ID=RS,Number=1,Type=Integer,Description=\"Reference repeat span\">\n"
       <<"##INFO=<ID=TA,Number=1,Type=Integer,Description=\"Position of nearby heterozygous read tag\">\n"
       <<"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Diploid genotype\">\n"
       <<"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n"
       <<"##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Informative depth\">\n"
       <<"##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
       <<"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";
    for(const auto&c:calls){out<<"chr20\t"<<c.pos+1<<"\t.\t"<<c.ref<<'\t';for(size_t k=0;k<c.alts.size();k++)out<<(k?",":"")<<c.alts[k];out<<'\t'<<int(c.qual)<<"\tPASS\t"<<(c.info.empty()?".":c.info)<<"\tGT:GQ:DP:AD\t"<<c.g1<<'/'<<c.g2<<':'<<c.gq<<':'<<c.dp<<':';for(size_t k=0;k<c.ad.size();k++)out<<(k?",":"")<<c.ad[k];out<<'\n';}
    if(calls.empty())out<<"chr20\t1\t.\t"<<reference[0]<<"\t.\t0\tNoCall\t.\tGT\t0/0\n";
    cerr<<"Called "<<calls.size()<<" records\n";return 0;
}catch(const exception&e){cerr<<"AuroraSmall: "<<e.what()<<'\n';return 1;}}
