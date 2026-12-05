// Residence of the piecewise-linear RK2 accepted-endpoint trajectory.
struct Residence {
 static constexpr double low=-100, high=-40, width=.5;
 static constexpr int bins=120;
 vector<vector<double>> table;
 int reversals=0;
 explicit Residence(int n, bool direct): table(n,vector<double>(bins+!direct,direct?0:-1)) {}
 void add(int i,double start,double end,double time,double dt,bool direct){
  if(max(start,end)<low || min(start,end)>high) return;
  if(end<=start) ++reversals;
  auto& row=table[i];
  if(direct){
   if(start==end){
    if(start>=low && start<high) row[int((start-low)/width)]+=dt;
    return;
   }
   double lo=min(start,end),hi=max(start,end);
   int first=max(0,int(floor((lo-low)/width)));
   int last=min(bins-1,int(floor((hi-low)/width)));
   for(int j=first;j<=last;j++){
    double overlap=min(hi,low+(j+1)*width)-max(lo,low+j*width);
    row[j]+=dt*max(0.,overlap)/(hi-lo);
   }
  }else if(end>start){
   int first=max(0,int(floor((start-low)/width))+1);
   int last=min(bins,int(floor((end-low)/width)));
   for(int j=first;j<=last;j++) row[j]=time+dt*(low+j*width-start)/(end-start);
  }
 }
 void write(const char* path,const vector<int>& lab,bool direct){
  if(reversals) throw runtime_error("Non-increasing segment touches analysis window");
  ofstream out(path);
  out<<setprecision(17);
  for(size_t i=0;i<lab.size();i++) if(lab[i]==2){
   out<<i;
   for(int j=0;j<bins;j++){
    if(!direct && (table[i][j]<0 || table[i][j+1]<=table[i][j]))
      throw runtime_error("Incomplete or unordered edge crossings");
    out<<','<<(direct?table[i][j]:table[i][j+1]-table[i][j]);
   }
   out<<'\n';
  }
  if(!out) throw runtime_error("Exposure output failed");
 }
};
