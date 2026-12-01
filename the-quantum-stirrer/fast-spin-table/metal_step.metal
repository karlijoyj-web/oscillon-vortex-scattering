#include <metal_stdlib>
using namespace metal;
#pragma clang fp reassociate(off)
#pragma clang fp contract(off)

inline void accumulate(device float& value, device float& error, float delta) {
    float old=value, increment=delta+error, sum=old+increment;
    error=increment-(sum-old);
    value=sum;
}
inline void accumulate2(device float2& value, device float2& error, float2 delta) {
    float2 old=value, increment=delta+error, sum=old+increment;
    error=increment-(sum-old);
    value=sum;
}
kernel void kick(device const float* f,device const float* fe,device float* p,device float* pe,
                 device float2* z,device float2* ze,device const float* par,constant float& h,
                 uint k [[thread_position_in_grid]]) {
    uint n=uint(par[4]), mask=n-1, x=k% n,y=k/n;
    uint a=y*n+((x+1)&mask),b=y*n+((x-1)&mask),c=((y+1)&mask)*n+x,d=((y-1)&mask)*n+x;
    float q=f[k],q2=q*q,lap=(f[a]-q)+(f[b]-q)+(f[c]-q)+(f[d]-q);
    lap+=(fe[a]-fe[k])+(fe[b]-fe[k])+(fe[c]-fe[k])+(fe[d]-fe[k]);
    float2 v=z[k]; float rho=dot(v,v);
    accumulate(p[k],pe[k],h*(par[0]*lap+q*(-1+q2*(1-1.08f*q2)-2*par[2]*rho)));
    float phi=-h*(par[1]*(rho-1)+par[2]*q2),s=sin(.5f*phi);
    accumulate2(z[k],ze[k],(-2*s*s)*v+sin(phi)*float2(-v.y,v.x));
}
kernel void drift(device float* f,device float* fe,device const float* p,device float2* z,
                  device float2* ze,device const float2* dz,device const float* par,
                  uint k [[thread_position_in_grid]]) {
    accumulate(f[k],fe[k],par[3]*p[k]);
    accumulate2(z[k],ze[k],dz[k]);
}
