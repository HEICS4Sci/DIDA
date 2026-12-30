// Replay just the 4 exchanges of the 16+16 KP case. No model or assimilation.
#include "gtc.h"
#include "gtc_fe.h"
#include "fusionengine_data.h"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <ctime>
#include <sched.h>
#include <unistd.h>
#include <vector>

namespace {
constexpr int D=10000, N=10001, block=64*32*69, count=16*block;

void require(bool ok, const char *msg) {
    if (!ok) {
        fprintf(stderr,"REPLAY ERROR %s\n",msg);
        MPI_Abort(MPI_COMM_WORLD,2);
        std::abort();
    }
}

double mono_time() {
    timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec+t.tv_nsec*1e-9;
}

void device_probe(int rank, bool mpi, const char *phase) {
    if (!rank) {
        std::ifstream file("/proc/net/dev");
        std::string line;
        while(std::getline(file,line)) {
            auto pos=line.find(':');
            if(pos==std::string::npos) continue;
            std::istringstream row(line.substr(pos+1));
            unsigned long long rx,skip,tx;
            row>>rx;
            for(int i=0;i<7;i++) row>>skip;
            if(row>>tx) fprintf(stderr,"[device] %s %s %llu %llu\n",phase,line.substr(0,pos).c_str(),rx,tx);
        }
    }
    if(!mpi) return;
    MPI_Barrier(MPI_COMM_WORLD);
    int gid;
    MPI_Comm_rank(MPI_COMM_WORLD,&gid);
    if(!rank) {
        double best=1e9,ref=0,offset=0;
        for(int i=0;i<128;i++) {
            double value=0;
            if(!gid) {
                double begin=mono_time();
                MPI_Send(&value,1,MPI_DOUBLE,16,120,MPI_COMM_WORLD);
                MPI_Recv(&value,1,MPI_DOUBLE,16,121,MPI_COMM_WORLD,MPI_STATUS_IGNORE);
                double end=mono_time();
                if(end-begin<best) {best=end-begin;ref=(begin+end)/2;offset=value-ref;}
            } else {
                MPI_Recv(&value,1,MPI_DOUBLE,0,120,MPI_COMM_WORLD,MPI_STATUS_IGNORE);
                value=mono_time();
                MPI_Send(&value,1,MPI_DOUBLE,0,121,MPI_COMM_WORLD);
            }
        }
        if(!gid) fprintf(stderr,"[calibrate] %s %.9f %.9f %.9f\n",phase,ref,offset,best);
    }
    MPI_Barrier(MPI_COMM_WORLD);
}

void probe(int rank, int seq) {
    cpu_set_t cpus;
    CPU_ZERO(&cpus);
    const int cpu = 38*rank;
    char path[120], host[256]={};
    snprintf(path,sizeof path,"/sys/devices/system/cpu/cpu%d/node%d",cpu,rank);
    require(!sched_getaffinity(0,sizeof cpus,&cpus) && CPU_COUNT(&cpus)==1 &&
            CPU_ISSET(cpu,&cpus) && sched_getcpu()==cpu && !access(path,F_OK) &&
            !gethostname(host,sizeof host-1),"affinity");
    host[strcspn(host,".")]=0;
    fprintf(stderr,"[placement] %d %s %d %d\n",seq,host,cpu,rank);
}

// Each (event,member,z,y,x) maps to a distinct, exactly representable f32.
// DA has contiguous w,z,y,x and NN has x,y,z,w. SDK input uses the same
// peer blocks as fe_pack_pair_tile / fe_pack_pair_shard, outside the call.
// The SDK exchanges contiguous peer blocks. Time the application-side
// WZYX/XYZW conversion separately from FE's plan and three data stages.
void layout(std::vector<float>& field, std::vector<float>& wire, bool da, bool tx) {
    for (int peer=0;peer<16;peer++) {
        for (int x=0;x<64;x++) for (int y=0;y<32;y++) for (int z=0;z<69;z++) {
            int i=(x*32+y)*69+z;
            int pos=da?16*i+peer:peer%4*64+x+256*(peer/4*32+y+128*z);
            if (tx) wire[peer*block+i]=field[pos];
            else field[pos]=wire[peer*block+i];
        }
    }
}

void pattern(std::vector<float>& buf, int rank, bool da, bool sdk, int seq, bool fill) {
    for (int peer=0;peer<16;peer++) {
        const int tile=da?rank:peer, member=da?peer:rank;
        for (int i=0;i<block;i++) {
            const int x=tile%4*64+i/(32*69), y=tile/4*32+(i/69)%32, z=i%69;
            const int spatial=x+256*(y+128*z);
            const int pos=sdk?peer*block+i:(da?16*i+member:spatial);
            const unsigned bits=0x3f000000u+spatial+count*(member+16*seq);
            float v;
            std::memcpy(&v,&bits,sizeof v);
            if (fill) buf[pos]=v;
            else require(buf[pos]==v,"incorrect received value");
        }
    }
}
}

int main(int argc,char **argv) {
    MPI_Init(&argc,&argv);
    require(argc==3,"role and implementation required");
    const bool da=!strcmp(argv[1],"da"), mpi=!strcmp(argv[2],"mpi"), sdk=!strcmp(argv[2],"sdk");
    int world,rank;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&world);
    require(world==(mpi?32:16) && (!mpi || da==(rank<16)),"incorrect rank mapping");
    rank%=16;
    const bool diagnose=std::getenv("GTC_GAP")!=nullptr;
    // Four warmups, six measured pairs, four drain pairs. All measured
    // generations both acquire and release a credit, even with four slots.
    const int cycles=std::getenv("GTC_SLOT_BENCH")?14:(diagnose?5:2);
    MPI_Comm task;
    MPI_Comm_split(MPI_COMM_WORLD,da,rank,&task);
    probe(rank,0);
    const int x=da?1+64*(rank%4):1, y=da?1+32*(rank/4):1, w=da?1:rank+1;
    const int xe=da?x+63:256, ye=da?y+31:128, we=da?16:w;
    int dims[]={da?16:256,da?69:128,da?32:69,da?64:1};
    int64_t counts[16];
    std::fill(counts,counts+16,block);
    std::vector<float> buf(count);
    const bool convert=sdk && std::getenv("GTC_SLOT_BENCH");
    std::vector<float> wire(convert?count:0);
    gtc_fe *fe=nullptr;
    gtc_grid *grid=nullptr;
    gtc_trans *n2d=nullptr,*d2n=nullptr;
    fs_data_client *client=nullptr;
    double begin=MPI_Wtime();
    if (mpi) {
        grid=gtc_grid_create(MPI_COMM_WORLD,da?D:N,x,xe,y,ye,1,69,w,we);
        n2d=gtc_trans_create(grid,"mstage",N,D);
        d2n=gtc_trans_create(grid,"mstage",D,N);
        for (auto t : {n2d,d2n})
            gtc_trans_mstage_set_style(t,"3stage+fastsetup+ondemandbuffer+color:10000+window:8");
        gtc_trans_setup(n2d);
        gtc_trans_setup_revert(d2n,n2d);
    } else if (sdk) {
        require(!fs_data_open_from_env(0,&client),"open SDK");
    } else {
        int status;
        fe=gtc_fe_create(da?GTC_FE_ROLE_DA:GTC_FE_ROLE_NN,rank,16,16,16,D,N,
                         x,xe,y,ye,1,69,w,we,GTC_FE_TYPE_F32,1,cycles,&status);
        require(fe && !status,fe?gtc_fe_error(fe):"open bridge");
    }
    fprintf(stderr,"[init] %.9f\n",MPI_Wtime()-begin);
    if (diagnose) device_probe(rank,mpi,"before");
    for (int i=0;i<2*cycles;i++) {
        const bool down=i%2, tx=da==down;
        if (tx) pattern(buf,rank,da,sdk && !convert,i,true);
        else std::fill(buf.begin(),buf.end(),0.f);
        MPI_Barrier(task);
        if (mpi) {
            gtc_trans_run_f32(down?d2n:n2d,buf.data(),da?"w:z:y:x":"x:y:z:w");
        } else if (sdk) {
            fs_alltoallv_info a={};
            const double start=mono_time();
            if (convert && tx) layout(buf,wire,da,true);
            const double packed=mono_time();
            // Keep caller layout skew out of the measured reuse decision.
            if (convert) MPI_Barrier(task);
            begin=MPI_Wtime();
            const int status=fs_data_alltoallv_f32(client,tx?FS_A2AV_SEND:FS_A2AV_RECV,
                            convert?wire.data():buf.data(),buf.size(),16,counts,nullptr,FS_A2AV_GTC3,90.,&a);
            require(!status,fs_data_error_message(client));
            const double returned=mono_time();
            if (convert && !tx) layout(buf,wire,da,false);
            if (convert) fprintf(stderr,"[layout] %.9f %.9f %.9f %.9f\n",start,packed,returned,mono_time());
            fprintf(stderr,"[fe-native] %lld %d %lld %lld %lld %lld %lld %.9f\n",
                    (long long)a.sequence,int(tx),(long long)a.generation,(long long)a.stages,
                    (long long)a.reused,(long long)a.sent_frames,(long long)a.received_frames,
                    MPI_Wtime()-begin);
        } else {
            const int status=gtc_fe_run(fe,down?GTC_FE_PLAN_D2N:GTC_FE_PLAN_N2D,
                         i?GTC_FE_EVENT_CYCLE:GTC_FE_EVENT_INIT,(i+1)/2,
                         da?GTC_FE_LAYOUT_WZYX:GTC_FE_LAYOUT_XYZW,dims,buf.data());
            require(!status,gtc_fe_error(fe));
        }
        probe(rank,i+1);
        if (!tx) pattern(buf,rank,da,sdk && !convert,i,false);
        fprintf(stderr,"[checked] %d %d\n",i+1,tx?0:count);
    }
#ifdef FS_DATA_HAS_ALLTOALLV_DRAIN
    if (convert) {
        const double t=mono_time();
        require(!fs_data_alltoallv_drain(client,90.),fs_data_error_message(client));
        fprintf(stderr,"[slot-final] %.9f %.9f\n",t,mono_time());
        require(!fs_data_alltoallv_drain(client,90.),"repeat drain");
    }
#endif
    if (diagnose) {
        MPI_Barrier(task);
        device_probe(rank,mpi,"after");
    }
    if (fe) {
        const double t=mono_time();
        require(!gtc_fe_final(fe),"bridge final");
        if (std::getenv("GTC_SLOT_BENCH"))
            fprintf(stderr,"[slot-final] %.9f %.9f\n",t,mono_time());
        require(!gtc_fe_destroy(fe),"bridge close");
    }
    if (client) fs_data_close(client);
    if (grid) {
        gtc_trans_destroy(d2n);
        gtc_trans_destroy(n2d);
        gtc_grid_destroy(grid);
    }
    MPI_Comm_free(&task);
    MPI_Finalize();
    return 0;
}
