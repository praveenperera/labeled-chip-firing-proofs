#include "coords.cuh"
#include <vector>
__global__ void previous(const Line* input,U n,Key*tab,U mask,Stats*st){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=n)return;
    Key a=0;
    U seen=0;
    for(int x=0;x<17;x++){
        int c=input[i].s[4+x];
        int l=c>='a'?c-'a'+9:c-'1';
        if(l<0||l>=17||(seen&(1u<<l))){atomicOr(&st->error,128u);return;}
        seen|=1u<<l;
        if(l!=8)a|=Key(x&15)<<(4*(l-(l>8)));
    }
    put(tab,mask,a,st);
}

constexpr U PERM=(1u<<20)-1;
constexpr U INDEX=(1u<<25)-1;
constexpr U ROOM=8000000;
struct Candidate{U set[17];};
struct Data{
    Key *known,*filter;
    U valid[1<<17],rank[1<<17],rows[17],count[17],tests[17][4096];
    U lower[137],upper[137],needed[65536],missing[65536],minimal[65536];
    U n,next,covered,upperTotal;
    Stats st;
};
struct Entry{Key word;U cuts;};
__device__ bool has(const Key*tab,U mask,Key value){
    U p=hashkey(value)&mask;
    for(int r=0;r<1024;r++,p=(p+1)&mask){
        Key k=tab[p];
        if(!k)return false;
        if(k==value)return true;
    }
    return false;
}
__device__ U reverse_mask(U m){return __brev(m)>>16;}
__device__ U canonical(U m){return min(m,reverse_mask(m));}
__global__ void down(Data*d,const Key*snapshot){
    U idx=blockDim.x*blockIdx.x+threadIdx.x;
    Key a=snapshot[idx];
    if(!a)return;
    U mid=center(a),x=get(a,mid,0);
    for(int j=0;j<16;j++){
        U y=get(a,mid,j+1);
        if(x>y){
            Key b=a,delta=(x^y)&15;
            if(j!=8)b^=delta<<(4*(j-(j>8)));
            if(j+1!=8)b^=delta<<(4*(j+1-(j+1>8)));
            if(!has(snapshot,PERM,b)){
                put(d->known,PERM,b,&d->st);
                atomicOr(&d->next,1u);
            }
        }
        x=y;
    }
}
__device__ Key encode(const Candidate& c,U cuts,const Data* d){
    const U id=cuts;Key result=0;
    while(cuts){
        U j=__ffs(cuts);
        result=(result<<5)|d->rank[c.set[j]];
        cuts&=cuts-1;
    }
    return (result<<16)|id;
}
__global__ void register_values(Data*d,const Entry*es,U n){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=n)return;
    Key word=es[i].word;
    U m=es[i].cuts;
    for(int side=0;side<2;side++){
        if(side){word=flip(word);m=reverse_mask(m);}
        put(d->known,PERM,word,&d->st);
        if(__popc(m)==1){
            int k=__ffs(m);
            U pos=0,mid=center(word);
            for(int j=0;j<k;j++)pos|=1u<<get(word,mid,j);
            if(atomicExch(d->valid+pos,1u)==0){
                U idx=atomicAdd(d->rows+k,1u);
                if(idx>=32)atomicOr(&d->st.error,2u);
                d->rank[pos]=idx;
            }
        }
    }
}
__global__ void register_tests(Data*d,const Entry*es,U n){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=n)return;
    Key word=es[i].word;
    U m=es[i].cuts;
    if(__popc(m)==1)return;
    if(__popc(m)>9){atomicOr(&d->st.error,8u);return;}
    for(int side=0;side<2;side++){
        if(side){word=flip(word);m=reverse_mask(m);}
        if(!atomicExch(d->needed+m,1u)){
            U k=32-__clz(m),idx=atomicAdd(d->count+k,1u);
            if(idx>=4096){atomicOr(&d->st.error,4u);return;}
            d->tests[k][idx]=m;
        }
        Candidate c;
        c.set[0]=0;U mid=center(word);
        for(int j=0;j<16;j++){
            c.set[j+1]=c.set[j]|(1u<<get(word,mid,j));
            if(!d->valid[c.set[j+1]])atomicOr(&d->st.error,16u);
        }
        put(d->filter,INDEX,encode(c,m,d),&d->st);
    }
}
__global__ void grow(Data*d,const Candidate*from,Candidate*to,U n,int k){
    U i=blockDim.x*blockIdx.x+threadIdx.x;if(i>=n)return;
    Candidate c=from[i];
    U free=(1u<<17)-1-c.set[k-1];
    while(free){
        U x=free&-free;
        free-=x;
        U next=c.set[k-1]|x;
        if(!d->valid[next])continue;
        c.set[k]=next;
        bool good=true;
        for(int j=0;j<d->count[k];j++){
            U m=d->tests[k][j];
            if(!has(d->filter,INDEX,encode(c,m,d))){good=false;break;}
        }
        if(good){
            U slot=atomicAdd(&d->next,1u);
            if(slot>=ROOM){atomicOr(&d->st.error,32u);return;}
            to[slot]=c;
        }
    }
}
__global__ void classify(Data*d,const Candidate*from,U n,Line*lines,Key*pending){
    U i=blockDim.x*blockIdx.x+threadIdx.x;if(i>=n)return;
    Candidate c=from[i];
    U m=0,prev=0,inv=0;
    Key a=0;
    for(int j=0;j<17;j++){
        U prefix=j==16?131071:c.set[j+1];
        U x=__ffs(prefix^c.set[j])-1;
        inv+=__popc(prefix>>(x+1));
        if(prev>x)m|=1u<<(j-1);
        if(j!=8)a|=Key(x&15)<<(4*(j-(j>8)));
        prev=x;
    }
    atomicAdd(d->upper+inv,1u);
    if(has(d->known,PERM,a)){
        atomicAdd(d->lower+inv,1u);
        U slot=atomicAdd(&d->covered,1u);
        if(slot>=MAXOUT){atomicOr(&d->st.error,256u);return;}
        Line line;
        for(int j=0;j<17;j++)line.s[4+get(a,center(a),j)]="123456789abcdefgh"[j];
        line.s[0]='0'+inv/100;line.s[1]='0'+(inv/10)%10;line.s[2]='0'+inv%10;
        line.s[3]='\t';line.s[21]='\n';lines[slot]=line;
        return;
    }
    if(a<=flip(a))pending[atomicAdd(&d->upperTotal,1u)]=a;
    atomicAdd(d->missing+canonical(m),1u);
    U mid=center(a);
    for(U tmp=m;tmp;tmp&=tmp-1){
        int j=__ffs(tmp)-1;
        U delta=(get(a,mid,j)^get(a,mid,j+1))&15;
        Key b=a;
        if(j!=8)b^=Key(delta)<<(4*(j-(j>8)));
        if(j+1!=8)b^=Key(delta)<<(4*(j+1-(j+1>8)));
        if(!has(d->known,PERM,b))return;
    }
    atomicAdd(d->minimal+canonical(m),1u);
}
__global__ void summarize(Data*d,U n){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(!i)printf("lower=%u upper=%u flags=%u\n",d->covered,n,d->st.error);
    if(i<137&&d->upper[i])printf("inv=%u lower=%u upper=%u\n",i,d->lower[i],d->upper[i]);
    if(i<=16&&i>0){
        U groups=0,groups_min=0,missing=0,base=0;
        for(U m=1;m<65536;m++)if(__popc(m)==i){
            groups+=d->missing[m]!=0;missing+=d->missing[m];
            groups_min+=d->minimal[m]!=0;base+=d->minimal[m];
        }
        if(groups)printf("cuts=%u groups=%u missing=%u basis_groups=%u minimal=%u\n",i,groups,missing,groups_min,base);
    }
}
__global__ void make_requests(Data*d,U*out,U*len){
    U m=blockDim.x*blockIdx.x+threadIdx.x;
    if(d->minimal[m])out[atomicAdd(len,1u)]=m;
}
extern "C" int run_gpu(){
    Data*d; Key *filter,*known;
    CUDA(cudaMalloc(&d,sizeof(Data)));CUDA(cudaMemset(d,0,sizeof(Data)));
    CUDA(cudaMalloc(&filter,(INDEX+1)*sizeof(Key)));CUDA(cudaMemset(filter,0,(INDEX+1)*sizeof(Key)));
    CUDA(cudaMalloc(&known,(PERM+1)*sizeof(Key)));CUDA(cudaMemset(known,0,(PERM+1)*sizeof(Key)));
    CUDA(cudaMemcpy(&d->filter,&filter,sizeof(filter),cudaMemcpyHostToDevice));
    CUDA(cudaMemcpy(&d->known,&known,sizeof(known),cudaMemcpyHostToDevice));
    FILE* f=fopen(getenv("LOWER"),"rb");if(!f)return 4;
    Line *h=new Line[MAXOUT],*device;U n=fread(h,sizeof(Line),MAXOUT,f);
    if(!n||!feof(f)||ferror(f))return 5;
    fclose(f);
    CUDA(cudaMalloc(&device,n*sizeof(Line)));CUDA(cudaMemcpy(device,h,n*sizeof(Line),cudaMemcpyHostToDevice));
    previous<<<(n+127)/128,128>>>(device,n,known,PERM,&d->st);
    std::vector<Entry> host;
    U m;
    f=fopen(getenv("MANIFEST"),"r");if(!f)return 6;
    while(fscanf(f," color-%x.bin",&m)==1){
        char name[128];snprintf(name,sizeof(name),"color-%04x.bin",m);
        FILE* g=fopen(name,"rb");if(!g)return 7;
        Key v;
        while(fread(&v,sizeof(v),1,g)==1)host.push_back({v,m});
        if(ferror(g)||!feof(g)||fclose(g))return 8;
    }
    fclose(f);
    Entry* es;n=host.size();
    CUDA(cudaMalloc(&es,n*sizeof(Entry)));CUDA(cudaMemcpy(es,host.data(),n*sizeof(Entry),cudaMemcpyHostToDevice));
    register_values<<<(n+127)/128,128>>>(d,es,n);
    register_tests<<<(n+127)/128,128>>>(d,es,n);
    Key*snapshot;
    CUDA(cudaMalloc(&snapshot,(PERM+1)*sizeof(Key)));
    for(U step=0;step<136;step++){
        CUDA(cudaMemcpy(snapshot,known,(PERM+1)*sizeof(Key),cudaMemcpyDeviceToDevice));
        CUDA(cudaMemset(&d->next,0,sizeof(U)));
        down<<<(PERM+1)/256,256>>>(d,snapshot);
        U changed;CUDA(cudaMemcpy(&changed,&d->next,sizeof(U),cudaMemcpyDeviceToHost));
        if(!changed)break;
    }
    Candidate *src,*dst;
    CUDA(cudaMalloc(&src,ROOM*sizeof(Candidate)));CUDA(cudaMalloc(&dst,ROOM*sizeof(Candidate)));
    CUDA(cudaMemset(src,0,sizeof(Candidate)));n=1;
    for(int k=1;k<=16;k++){
        CUDA(cudaMemset(&d->next,0,sizeof(U)));
        grow<<<(n+127)/128,128>>>(d,src,dst,n,k);
        CUDA(cudaMemcpy(&n,&d->next,sizeof(U),cudaMemcpyDeviceToHost));
        U flags;CUDA(cudaMemcpy(&flags,&d->st.error,sizeof(U),cudaMemcpyDeviceToHost));
        if(flags||!n){fprintf(stderr,"stopped k=%d flags=%u n=%u\n",k,flags,n);return 10;}
        std::swap(src,dst);
    }
    Line*lines;CUDA(cudaMalloc(&lines,MAXOUT*sizeof(Line)));
    Key*pending;CUDA(cudaMalloc(&pending,n*sizeof(Key)));
    classify<<<(n+127)/128,128>>>(d,src,n,lines,pending);
    summarize<<<1,256>>>(d,n);
    U errors,covered;
    CUDA(cudaMemcpy(&errors,&d->st.error,sizeof(U),cudaMemcpyDeviceToHost));
    CUDA(cudaMemcpy(&covered,&d->covered,sizeof(U),cudaMemcpyDeviceToHost));
    if(errors)return 13;
    if(getenv("PENDING")){
        U len;CUDA(cudaMemcpy(&len,&d->upperTotal,sizeof(U),cudaMemcpyDeviceToHost));
        Key*words=new Key[len];CUDA(cudaMemcpy(words,pending,len*sizeof(Key),cudaMemcpyDeviceToHost));
        f=fopen(getenv("PENDING"),"wb");
        if(!f||fwrite(words,sizeof(Key),len,f)!=len||fclose(f))return 15;
    }
    if(getenv("EXPORT")){
        CUDA(cudaMemcpy(h,lines,covered*sizeof(Line),cudaMemcpyDeviceToHost));
        f=fopen(getenv("EXPORT"),"wb");
        if(!f||fwrite(h,sizeof(Line),covered,f)!=covered||fclose(f))return 14;
    }
    U* ids;CUDA(cudaMalloc(&ids,65536*sizeof(U)));
    CUDA(cudaMemset(&d->next,0,sizeof(U)));
    make_requests<<<256,256>>>(d,ids,&d->next);
    CUDA(cudaMemcpy(&n,&d->next,sizeof(U),cudaMemcpyDeviceToHost));
    U* list=new U[n];
    CUDA(cudaMemcpy(list,ids,n*sizeof(U),cudaMemcpyDeviceToHost));
    f=fopen(getenv("MISSING"),"w");if(!f)return 11;
    for(U j=0;j<n;j++)fprintf(f,"%04x\n",list[j]);
    if(fclose(f))return 12;
    return 0;
}
