// Isolate the 34 cross-host links. Stage all data before releasing readers.
// FE/TCP share task-local MPI worlds. MPI uses a single world. No FE changes.
#include "fusionengine_data.h"
#include <mpi.h>
#include <arpa/inet.h>
#include <netdb.h>
#include <netinet/tcp.h>
#include <sched.h>
#include <unistd.h>
#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <future>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {
using namespace std;
constexpr int B=64*32*69;
struct Hop {int nn,da,blocks;};
// Original NN->DA route, in receive order. DA->NN traverses its reverse.
const Hop hops[]={
 {16,0,12},{17,0,12},{16,1,4},{17,1,4},{18,1,6},{19,1,6},{18,2,10},{19,2,10},
 {20,3,6},{21,3,6},{20,4,10},{21,4,10},{22,5,12},{23,5,12},{22,6,4},{23,6,4},
 {24,7,12},{25,7,12},{24,8,4},{25,8,4},{26,8,6},{27,8,6},{26,9,6},{27,9,6},
 {26,10,4},{27,10,4},{28,10,6},{29,10,6},{28,11,10},{29,11,10},
 {30,12,6},{31,12,6},{30,13,10},{31,13,10}};
struct Link {
    int peer, id, fd=-1;
    vector<float> buf;
    fs_data_client *client=nullptr;
};
void check(bool good, const char* what) {
    if(!good) {fprintf(stderr,"WIRE FAILED %s errno=%d\n",what,errno); abort();}
}
double now() {timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9;}
void xfer(fs_data_client *c,const string& k,float *buf,uint64_t n,bool put) {
    int rc=put?fs_data_put_f32(c,k.c_str(),buf,n,1,&n,FS_ORDER_C,90):
               fs_data_get_f32(c,k.c_str(),buf,n,1,&n,FS_ORDER_C,1,1,90);
    if(rc) fprintf(stderr,"key=%s status=%d %s\n",k.c_str(),rc,fs_data_error_message(c));
    check(!rc,"FE transfer");
}
void bytes(int fd,void *ptr,size_t n,bool send_data) {
    char *p=(char*)ptr;
    while(n) {
        ssize_t z=send_data?send(fd,p,min(n,size_t(1<<20)),MSG_NOSIGNAL):recv(fd,p,n,0);
        if(z<0 && errno==EINTR) continue;
        check(z>0,"socket I/O");
        n-=z; p+=z;
    }
}
in_addr ip(const char *key) {
    addrinfo hints={}, *list=nullptr;
    hints.ai_family=AF_INET;
    check(getenv(key) && !getaddrinfo(getenv(key),nullptr,&hints,&list),"host");
    auto a=((sockaddr_in*)list->ai_addr)->sin_addr;
    freeaddrinfo(list);
    return a;
}
int connect_link(fs_data_client *control, int id, bool da) {
    auto addr=ip("DIDA_DA_HOST"), peer=ip("DIDA_NN_HOST");
    int fd=socket(AF_INET,SOCK_STREAM,0);
    check(fd>=0,"socket");
    sockaddr_in sa={}; sa.sin_family=AF_INET; sa.sin_addr=addr;
    socklen_t len=sizeof sa;
    float port=0;
    string k="wire/port/"+to_string(id);
    if(da) {
        check(!bind(fd,(sockaddr*)&sa,len) && !listen(fd,1) &&
              !getsockname(fd,(sockaddr*)&sa,&len),"bind");
        port=ntohs(sa.sin_port);
        xfer(control,k,&port,1,true);
        int client=accept(fd,(sockaddr*)&sa,&len);
        check(client>=0 && sa.sin_addr.s_addr==peer.s_addr,"peer");
        close(fd); fd=client;
    } else {
        xfer(control,k,&port,1,false);
        sa.sin_port=htons((int)port);
        check(!connect(fd,(sockaddr*)&sa,len),"connect");
    }
    timeval limit={90,0}; int one=1;
    check(!setsockopt(fd,SOL_SOCKET,SO_RCVTIMEO,&limit,sizeof limit) &&
          !setsockopt(fd,SOL_SOCKET,SO_SNDTIMEO,&limit,sizeof limit) &&
          !setsockopt(fd,IPPROTO_TCP,TCP_NODELAY,&one,sizeof one),"socket options");
    return fd;
}
void verify_cpu(int rank) {
    cpu_set_t mask;
    check(!sched_getaffinity(0,sizeof mask,&mask) && CPU_COUNT(&mask)==1 &&
          CPU_ISSET(rank*38,&mask) && sched_getcpu()==rank*38,"rank CPU");
}
void service_cpu(int cores, bool gap, bool spread) {
    cpu_set_t mask,seen;
    CPU_ZERO(&mask);
    for(int i=0;i<cores;i++)
        CPU_SET(spread?38*(2*i+1)+28:(gap?606:608)-cores+i,&mask);
    check(!sched_setaffinity(0,sizeof mask,&mask) &&
          !sched_getaffinity(0,sizeof seen,&seen) && CPU_EQUAL(&mask,&seen),"service CPU");
}
// The counters are node-wide. Use large deltas only to identify the path.
void devices(int seq, int rank) {
    if(rank) return;
    std::ifstream file("/proc/net/dev");
    string line;
    while(std::getline(file,line)) {
        auto colon=line.find(':');
        if(colon==string::npos) continue;
        std::istringstream row(line.substr(colon+1));
        unsigned long long rx,skip,tx;
        row>>rx;
        for(int i=0;i<7;i++) row>>skip;
        if(row>>tx) fprintf(stderr,"[wire-dev] %d %s %llu %llu\n",seq,line.substr(0,colon).c_str(),rx,tx);
    }
}
} // namespace

int main(int argc,char**argv) {
    alarm(480);
    int support;
    MPI_Init_thread(&argc,&argv,MPI_THREAD_FUNNELED,&support);
    check(argc==3 && support>=MPI_THREAD_FUNNELED,"args");
    const bool da=string(argv[1])=="da", mpi=string(argv[2])=="mpi";
    int rank,world;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank); MPI_Comm_size(MPI_COMM_WORLD,&world);
    check(world==(mpi?32:16) && (!mpi || da==(rank<16)),"world");
    rank%=16;
    int gid=rank+(da?0:16), cores=mpi?0:atoi(getenv("GTC_DIAG"));
    bool gap=getenv("GTC_GAP")!=nullptr, spread=gap && getenv("GTC_SPREAD");
    if(gap && !mpi) check(cores==8,"gap CPU count");
    verify_cpu(rank);
    char host[256]={};
    gethostname(host,sizeof host-1);host[strcspn(host,".")]=0;
    check(!access(("/sys/devices/system/cpu/cpu"+to_string(rank*38)+"/node"+
                   to_string(rank)).c_str(),F_OK),"NUMA");
    fprintf(stderr,"[wire-place] %d %s %d %d %d\n",gid,host,rank*38,rank,cores);
    fs_data_client *ctrl=nullptr,*shared=nullptr;
    if(!mpi) check(!fs_data_open_from_env(0,&ctrl) && !fs_data_open_from_env(0,&shared),"controls");
    vector<Link> links;
    int idx=0;
    for(auto h:hops) {
        if(h.da==gid || h.nn==gid) {
            Link x; x.id=idx; x.peer=da?h.nn:h.da;
            x.buf.resize(B*h.blocks);
            if(!mpi) {
                check(!fs_data_open_from_env(0,&x.client),"independent handle");
                x.fd=connect_link(ctrl,idx,da);
            }
            fprintf(stderr,"[wire-link] %d %d %zu\n",idx,x.peer,x.buf.size()*4);
            links.push_back(move(x));
        }
        idx++;
    }
    int seq=0;
    if(gap) devices(seq,rank);
    for(int rep=0;rep<5;rep++) {
        vector<string> modes={"fe","fe-many","fe-par","tcp","tcp-par"};
        if(gap && !spread) modes.insert(modes.end(),{"tcp-rank","tcp-rank-par"});
        if(mpi) modes={"mpi"};
        if(mpi && gap) modes.push_back("mpi-serial");
        rotate(modes.begin(),modes.begin()+rep%modes.size(),modes.end());
        for(auto mode:modes) for(int down:{0,1}) {
            ++seq;
            bool tx=da==bool(down), tcp=mode.find("tcp")==0, parallel=mode.find("-par")!=string::npos;
            string base="wire/"+to_string(down)+"/";
            auto pattern=[&](int id,size_t i){return float(1+seq*200000+id*4096+i%4096);};
            for(auto& x:links) {
                for(size_t i=0;i<x.buf.size();i++) x.buf[i]=tx?pattern(x.id,i):0;
                if(tx && !mpi && !tcp)
                    xfer(shared,base+to_string(x.id),x.buf.data(),x.buf.size(),true);
            }
            vector<thread> workers;
            atomic<int> parked{0};
            promise<void> release;
            auto gate=release.get_future().share();
            auto fetch=[&](Link& x) {
                verify_cpu(rank);
                if(tcp) {
                    int req=seq;
                    bytes(x.fd,&req,sizeof req,true);
                    bytes(x.fd,x.buf.data(),x.buf.size()*4,false);
                } else {
                    xfer(mode=="fe"?shared:x.client,base+to_string(x.id),x.buf.data(),x.buf.size(),false);
                }
            };
            if((tx && tcp) || (!tx && parallel)) {
                for(auto& x:links) workers.emplace_back([&,link=&x]{
                    if(tx) {
                        if(mode.find("tcp-rank")==0) verify_cpu(rank);
                        else service_cpu(cores,gap,spread);
                    }
                    parked++;
                    if(tx) {
                        int req=0;
                        bytes(link->fd,&req,sizeof req,false);
                        check(req==seq,"request");
                        bytes(link->fd,link->buf.data(),link->buf.size()*4,true);
                    } else {gate.wait();fetch(*link);}
                });
                while(parked!=int(links.size())) this_thread::yield();
            }
            MPI_Barrier(MPI_COMM_WORLD);
            if(!mpi) {
                if(!rank) {
                    float v=seq;
                    xfer(ctrl,base+"ready",&v,1,tx); check(v==seq,"ready");
                }
                MPI_Barrier(MPI_COMM_WORLD);
            }
            double start=now();
            if(mpi) {
                vector<MPI_Request> req(links.size());
                size_t j=0;
                for(auto& x:links) {
                    if(tx) MPI_Isend(x.buf.data(),x.buf.size(),MPI_FLOAT,x.peer,42,MPI_COMM_WORLD,&req[j++]);
                    else if(mode=="mpi-serial")
                        MPI_Recv(x.buf.data(),x.buf.size(),MPI_FLOAT,x.peer,42,MPI_COMM_WORLD,MPI_STATUS_IGNORE);
                    else MPI_Irecv(x.buf.data(),x.buf.size(),MPI_FLOAT,x.peer,42,MPI_COMM_WORLD,&req[j++]);
                }
                if(j) MPI_Waitall(j,req.data(),MPI_STATUSES_IGNORE);
            } else if(!tx) {
                if(parallel) release.set_value();
                else for(auto& x:links) fetch(x);
            }
            for(auto& w:workers) w.join();
            double end=now();
            size_t checked=0;
            if(!tx) for(auto& x:links) {
                for(size_t i=0;i<x.buf.size();i++) check(x.buf[i]==pattern(x.id,i),"payload");
                checked+=x.buf.size();
            }
            verify_cpu(rank);
            fprintf(stderr,"[wire] %d %s %d %d %.9f %.9f %zu\n",rep,mode.c_str(),down,int(tx),start,end,checked);
            MPI_Barrier(MPI_COMM_WORLD);
            if(!mpi && !rank) {
                float v=seq;
                xfer(ctrl,base+"done",&v,1,!tx); check(v==seq,"done");
            }
            if(gap) devices(seq,rank);
        }
    }
    for(auto& x:links) if(!mpi) {close(x.fd); fs_data_close(x.client);}
    if(!mpi) {fs_data_close(shared);fs_data_close(ctrl);}
    fprintf(stderr,"[wire-ok] %d\n",seq);
    MPI_Finalize();
    return 0;
}
