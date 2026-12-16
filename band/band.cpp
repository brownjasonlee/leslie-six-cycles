// Uniform verification of six Model B brackets over a predator growth interval. No external libraries.
// clang++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off band.cpp -o band
// See README.md for the argument. Input numbers are exact integer ratios.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cfenv>
#include <cfloat>
static_assert(FLT_EVAL_METHOD==0,"Use binary64 with no excess precision");
#include <cstring>
#include <limits>
#ifdef __FAST_MATH__
#error "unsafe floating point settings"
#endif
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8
              && std::numeric_limits<double>::digits==53);
void check(bool b,const char* msg){
 if(!b){std::fprintf(stderr,"Inconclusive: %s\n",msg);std::exit(2);}
}
inline double above(double a){
 if(a==0) return std::numeric_limits<double>::denorm_min();
 uint64_t k;
 std::memcpy(&k,&a,8); k+=(a>0?1:uint64_t(-1)); std::memcpy(&a,&k,8); return a;
}
inline double below(double a){return -above(-a);}
struct I{
 double l,h;
 I(double a=0):l(a),h(a){check(std::isfinite(a),"nonfinite point");}
 I(double a,double b):l(a),h(b){check(a<=b&&std::isfinite(a)&&std::isfinite(b),"invalid interval");}
 double mag()const{return std::max(-l,h);}
 bool zero()const{return l==0&&h==0;}
 bool inside(I b)const{return l>b.l&&h<b.h;}
};
inline I operator-(I a){return {-a.h,-a.l};}
inline I operator+(I a,I b){
 if(a.zero())return b; if(b.zero())return a;
 return {below(a.l+b.l),above(a.h+b.h)};
}
inline I operator-(I a,I b){return a+(-b);}
inline I operator*(I a,I b){
 if(a.zero()||b.zero())return 0;
 double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
 return {below(std::min(std::min(p,q),std::min(r,s))),
         above(std::max(std::max(p,q),std::max(r,s)))};
}
inline I operator/(I a,I b){
 check(b.l>0,"nonpositive divisor");
 return a*I(below(1/b.h),above(1/b.l));
}
struct D{
 I v,d;
 D(double a=0):v(a),d(0){}
 D(I a,I b=0):v(a),d(b){}
};
inline D operator-(D a){return {-a.v,-a.d};}
inline D operator+(D a,D b){return {a.v+b.v,a.d+b.d};}
inline D operator-(D a,D b){return a+(-b);}
inline D operator*(D a,D b){return {a.v*b.v,a.v*b.d+a.d*b.v};}
inline D operator/(D a,D b){
 I z=a.v/b.v; return {z,(a.d-z*b.d)/b.v};
}
inline I val(I x){return x;}
inline I val(D x){return x.v;}

// Truncated Taylor series in the chart parameter. Coefficients are either
// intervals or dual intervals for differentiation of the solution wrt r.
constexpr int N=11;
int m;
template <typename T> struct J{
 T a[N+1];
 J(double val=0){a[0]=T(val);}
 J(I val){a[0]=T(val);}
 T& operator[](int j){return a[j];}
 friend J operator+(const J& f,const J& g){
  J z; for(int k=0;k<=m;k++) z[k]=f.a[k]+g.a[k];return z;
 }
 friend J operator-(const J& f,const J& g){
  J z; for(int k=0;k<=m;k++) z[k]=f.a[k]-g.a[k];return z;
 }
 friend J operator*(const J& f,const J& g){
  J z; for(int k=0;k<=m;k++)for(int j=0;j<=k;j++)z[k]=z[k]+f.a[j]*g.a[k-j];return z;
 }
 friend J operator/(const J& f,const J& g){
  J z; for(int k=0;k<=m;k++){
   T t=f.a[k];for(int j=1;j<=k;j++)t=t-z[k-j]*g.a[j];
   z[k]=t/g.a[0];
  }return z;
 }
};
constexpr int coef[22]={-350000000,350000000,-350000000,350000000,212959434,306341955,
 350000000,-350000000,339252067,-337845638,350000000,-350000000,350000000,
 -251822162,65899360,-350000000,180162673,136404752,350000000,97567048,54043348,-50997111};
constexpr long long roots[6]={63436122771LL,529999966939LL,564835960069LL,689999994638LL,790714730752LL,850000015258LL};
struct Poly{
 double shift;
 I c[22];
 // Precompute coefficients of sum coef_j T_j(shift + w).
 void init(double a){
  shift=a;
  std::array<I,22> p{},q{};p[0]=1;q[0]=a;q[1]=1;
  for(int j=0;j<22;j++){
   std::array<I,22> r{};
   for(int k=0;k<22;k++){
    c[k]=c[k]+p[k]*I(coef[j]);
    r[k]=I(2)*(I(a)*q[k]+(k==0?I(0):q[k-1]))-p[k];
   }
   p=q;q=r;
  }
  for(I& b:c)b=b/I(10000000);
 }
};
Poly tab[65];
int quadrant;
template<class X> X sq(X t){return t*t;}
template<class X> X fourth(X t){return sq(sq(t));}
template<class T> J<T> field(J<T> t,J<T> r,T eta,bool domain=false){
 using X=J<T>;
 X l=1+sq(t),c=(1-sq(t))/l,s=2*t/l;
 for(int j=0;j<quadrant;j++){X copy=c;c=0-s;s=copy;}
 X U=r*c,V=r*s;
 // A and Z here are residual velocities divided by the radius.
 X a=0-U*(c*(U*(124*U-9)+24*V-133)+48*s)/(257*(2*sq(U)+4*U+3));
 X z=0-192*r*sq(8*c-s)/(16705*(U+1));
 X x=1+U,y=1+(U+8*V)/65;
 X u=(125*U)/13;
 X den=1+sq(u);
 I u2=val(u[0])*val(u[0]);
 I arg=(u2-1)/(1+u2);
 int which=std::clamp(int(std::round((arg.l+arg.h)*16))+32,0,64);
 const Poly& q=tab[which];
 X w=((1-q.shift)*sq(u)-(1+q.shift))/den;
 X p=q.c[21];
 for(int k=20;k>=0;k--)p=p*w+q.c[k];
 X e=u/sq(den);
 a=a-y*fourth(x*(6*sq(x)-1)/5)*fourth(e)*(125*c/(13*sq(den)))*p*(1-13*U+78*sq(U))*2197/(1953125*den);
 X shift;
 shift[0]=eta;
 X b=(z-a)/8+shift*(3*y*(8*c-s))/(257*x);
 X rate=X(24)/257+c*b-s*a;
 if(domain){
  check(val(r[0]).l>0&&val(x[0]).l>0&&val(y[0]).l>0&&val(rate[0]).l>0,
        "domain or positive angular speed");
 }
 return 2*r*(c*a+s*b)/(l*rate);
}
template<class T> J<T> series(I t0,T r0,T eta,int order){
 J<T> t(t0),r;
 r[0]=r0;t[1]=T(1);
 for(m=0;m<order;m++){
  J<T> y=field(t,r,eta);
  r[m+1]=y[m]/T(m+1);
 }
 return r;
}
template<class T> T taylor(J<T>& coeff,T last,double h){
 T z=last;
 for(int k=N-1;k>=0;k--)z=z*T(h)+coeff[k];
 return z;
}
// Extrema of x-1 in percent on the full interval of initial radii.
struct Ranges{
 I lo,hi;
 bool first=true;
 void record(I x){
  if(first){lo=hi=x;first=false;return;}
  lo=I(std::min(lo.l,x.l),std::min(lo.h,x.h));
  hi=I(std::max(hi.l,x.l),std::max(hi.h,x.h));
 }
 void inspect(I r0,I F,double t0,double h){
  constexpr int subdivisions=256;
  double dt=h/subdivisions;
  for(int j=0;j<subdivisions;j++){
   I elapsed(j*dt,(j+1)*dt);
   I t=I(t0)+elapsed;
   I T=1+sq(t);
   I c=(1-sq(t))/T,s=2*t/T;
   for(int k=0;k<quadrant;k++){I copy=c;c=-s;s=copy;}
   record(100*c*(r0+elapsed*F));
  }
 }
} ranges;
// s=(3/257)(1+eta), eta in [0,100/10^6].
struct State{I center,slope,effect;};
const I width=I(450)/1000000;
constexpr int basepieces=18;
const I mid=I(100)/2000000;
const I offset_eta=I(-1,1)*mid;
const I full=mid+offset_eta;

// Enclose an entire scalar solution and its first variation. For an initial
// derivative of 1 take e=0. For the sensitivity to eta take e=1.
D tube(I in,I seed,I e,I time,double h){
 D box(in+I(-h,h)*0.03,seed+I(-h,h)*0.5);
 for(int attempt=0;attempt<10;attempt++){
  m=0;
  J<D> radius;radius[0]=box;
  D b=field(J<D>(time),radius,D(full,e),true)[0];
  D inc=b*D(I(0,h));
  if((in+inc.v).inside(box.v)&&(seed+inc.d).inside(box.d))return box;
  box=D(in+I(-2,2)*inc.v.mag(),seed+I(-2,2)*inc.d.mag());
 }
 check(false,"failed joint tube");
 return {};
}
State step(State a,double t0,double h,I brad){
 I in=a.center+brad*a.slope+offset_eta*a.effect;
 I time(t0,t0+h);
 D box=tube(in,1,0,time,h);
 D aux=tube(in,a.effect,1,time,h);
 m=0;
 J<I> range;range[0]=box.v;
 ranges.inspect(in,field(J<I>(time),range,full,true)[0],t0,h);
 D rem=series(time,box,D(full,0),N)[N];
 D prm=series(time,aux,D(full,1),N)[N];
 J<I> p=series(I(t0),a.center,mid,N-1);
 J<D> v=series(I(t0),D(in,1),D(full,0),N-1);
 J<D> w=series(I(t0),D(in,a.effect),D(full,1),N-1);
 I cm=taylor(p,rem.v,h);
 I local=taylor(v,rem,h).d;
 I eff=taylor(w,prm,h).d;
 check(local.l>0,"inconclusive slope sign");
 return {cm,local*a.slope,eff};
}
// Hexadecimal bounds are exact. Display decimal limits two ulps farther out.
void show(const char *name,I b){
 std::printf(" %s [%.17g, %.17g]  [%a, %a]\n",name,
             below(below(b.l)),above(above(b.h)),b.l,b.h);
}
void solve(int i,int count){
 const int pieces=(i==0 ? basepieces*3 : basepieces);
 I center=I(double(roots[i]))/1e13;
 I amplitude(0);bool initialized=false;
 double h=1./count;
 // Equal closed sub-brackets for a tighter derivative interval. The central point
 // is propagated separately. Include its derivative in the common hull.
 auto propagate=[&](I start,I brad){
  ranges=Ranges();
  State result{start,1,0};
  for(quadrant=0;quadrant<4;quadrant++){
   for(int k=0;k<count;k++)result=step(result,k*h,h,brad);
  }
  // Enclose each trajectory's peak-to-peak range on this piece first.
  // Then hull all piece ranges so the bound holds for every trajectory.
  I local=ranges.hi-ranges.lo;
  amplitude=initialized?I(std::min(amplitude.l,local.l),std::max(amplitude.h,local.h)):local;
  initialized=true;
  return result;
 };
 I offset=width/pieces;
 I halfbox=I(-1,1)*offset;
 State a=propagate(center,0);
 for(int p=0;p<pieces;p++){
  State sub=propagate(center+(2*p+1-pieces)*offset,halfbox);
  a.slope=I(std::min(a.slope.l,sub.slope.l),std::max(a.slope.h,sub.slope.h));
 }
 I shift=a.center-center+offset_eta*a.effect;
 auto boundary=[&](I initial){
  State v=propagate(initial,0);
  return v.center-initial+offset_eta*v.effect;
 };
 I minus=boundary(center-width),plus=boundary(center+width);
 std::printf("bracket %d centered at %lld / 10000000000000\n",i+1,roots[i]);
 show("center displacement",shift);
 show("left displacement",minus);
 show("right displacement",plus);
 show("return derivative",a.slope);

 show("prey peak-to-peak (%)",amplitude);
 bool attracts=(i%2==1);
 check(a.slope.l>0,"nonpositive return derivative");
 if(attracts){
  check(minus.l>0&&plus.h<0&&a.slope.h<1,"attractor test");
  check(amplitude.l>10,"attractor prey span");
 }else{
  check(minus.h<0&&plus.l>0&&a.slope.l>1,"repeller test");
 }
 std::fflush(stdout);
 std::puts(attracts?" PASS attracting":" PASS repelling");
}
int main(int argc,char** argv){
 check(std::fegetround()==FE_TONEAREST,"rounding mode");
 volatile double den=std::numeric_limits<double>::denorm_min();
 check(den>0 && den+den>den && den*2>den && den/0.5>den,"subnormal support");
 for(int k=0;k<=64;k++)tab[k].init((k-32)/32.);
 check(argc==1||(argc==2&&std::strcmp(argv[1],"--refined")==0),"use no arguments or --refined");
 const int count=argc==1?64:128;
 check((count&(count-1))==0,"dyadic time grid");
 std::printf("Rational chart calculation, Taylor order %d, %d steps per quadrant, half-width 450e-6, eta from 0 to 100 ppm, %d pieces (triple on first orbit)\n",N,count,basepieces);
 for(int i=0;i<6;i++){
  if(i>0)check(roots[i]-roots[i-1]>9000000000LL,"overlapping brackets");
  solve(i,count);
 }
 std::puts("PASS six disjoint brackets including three attractors above 10 percent prey span");
}
