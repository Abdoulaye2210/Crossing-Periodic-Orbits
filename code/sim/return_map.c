/* return map of the planar Filippov system to {u2=1,u1<x_L}: theta -> P(theta), R2 arc by RK4 with small step and
   Newton landing, R1 arc by the closed form of the linear focus.  usage: ret beta th0 th1 n */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static double eps=5e-5, al=0.1, be;
static void g2(const double*u,double*d){d[0]=-u[0]+u[1]/al+eps*u[0]*u[0];d[1]=-al*u[0]-u[1]+eps*(u[0]*u[0]+u[1]*u[1]);}
static void rk(const double*u,double h,double*o){double a[2],b[2],c[2],d[2],v[2];g2(u,a);for(int i=0;i<2;i++)v[i]=u[i]+.5*h*a[i];g2(v,b);for(int i=0;i<2;i++)v[i]=u[i]+.5*h*b[i];g2(v,c);for(int i=0;i<2;i++)v[i]=u[i]+h*c[i];g2(v,d);for(int i=0;i<2;i++)o[i]=u[i]+h/6*(a[i]+2*b[i]+2*c[i]+d[i]);}
static double P(double th){double u[2]={-th,1.0},o[2];double h=0.0005;int first=1;
 for(long k=0;k<200000;k++){rk(u,h,o);if(!first&&o[1]<1.0){double t=h*(u[1]-1)/(u[1]-o[1]);for(int q=0;q<30;q++){double w[2],d[2];rk(u,t,w);g2(w,d);double dt=-(w[1]-1)/d[1];t+=dt;if(fabs(dt)<1e-16)break;}rk(u,t,o);u[0]=o[0];u[1]=1;break;}u[0]=o[0];u[1]=o[1];first=0;}
 double b=be+eps,x=u[0]; if(x<=b) return -1; /* slides */
 /* R1: e^{bt}( x cos t + sin t , -x sin t + cos t ), first return to 1 with t in (pi/2.., 3pi/2+..) */
 double lo=1.0,hi=6.2; double f; /* u2<1 just after start; find first t with u2=1 */
 double t=0.5; double s=0.01; while(t<7){f=exp(b*t)*(-x*sin(t)+cos(t))-1; if(f>0)break; t+=s;} lo=t-s;hi=t;
 for(int q=0;q<80;q++){double m=.5*(lo+hi);f=exp(b*m)*(-x*sin(m)+cos(m))-1;if(f>0)hi=m;else lo=m;} t=.5*(lo+hi);
 return -exp(b*t)*(x*cos(t)+sin(t));}
int main(int c,char**v){be=atof(v[1]);double a=log(atof(v[2])),b=log(atof(v[3]));int n=atoi(v[4]);double pt=0,pd=0;int have=0;
 printf("%.7f",be);for(int i=0;i<=n;i++){double th=exp(a+(b-a)*i/n);double p=P(th);if(p<0){have=0;continue;}double d=log(p/th);if(have&&pd*d<0){double lo=log(pt),hi=log(th),dl=pd;for(int q=0;q<60;q++){double m=.5*(lo+hi),pm=log(P(exp(m)))-m;if(pm*dl>0)lo=m;else hi=m;}printf("  %.4f(%s)",exp(.5*(lo+hi)),pd<0?"U":"S");}pt=th;pd=d;have=1;}printf("\n");return 0;}
