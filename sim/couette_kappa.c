/* Clean steady-state 2D planar Couette cell between two flat frictional walls:
 * Left wall (x=0) moves at -vw, right wall (x=W) moves at +vw, periodic in y (Ly), zero gravity.
 * Exact contact law of sim/dem.c.
 * Usage: couette_kappa muw mu Ifac phi vw W Ly kn seed [rwall]
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct { int n, cap; int *j; double *xi; } CList;
static int N;
static double W = 20.0, Ly = 20.0, kn = 5e5, ktr = 2.0/7.0, polyd = 0.1, e_pp = 0.8, e_w = 0.8;
static double mu = 0.5, muw = 0.5, Ifac = 1.0, rwall = 0.0, dt, bfac_pp, bfac_w, vw = 1.0;
static double *x, *y, *vx, *vy, *w, *fx, *fy, *tq, *r, *m, *I;
static CList *cold, *cnew;
static int ncx, ncy, *head, *nxt;
static double csz;
static double sum_Fn = 0, sum_Ft = 0, sum_slid = 0, sum_wc = 0, sum_Nc = 0;
static double sum_vw1 = 0, cnt_vw1 = 0, sum_vw2 = 0, cnt_vw2 = 0, sum_sp1 = 0;
static double sum_vprof[20], cnt_vprof[20];
static long acc_steps = 0;
static unsigned long long rng_s = 88172645463325252ULL;
static double urand(void) {
    rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17;
    return (rng_s >> 11) * (1.0 / 9007199254740992.0);
}
static void clist_init(CList *c, int cap) { c->n=0; c->cap=cap; c->j=malloc(sizeof(int)*cap); c->xi=malloc(sizeof(double)*cap); }
static double find_xi(int i, int j) { for (int k=0;k<cold[i].n;k++) if (cold[i].j[k]==j) return cold[i].xi[k]; return 0.0; }
static void store_xi(int i, int j, double xi) { if (cnew[i].n<cnew[i].cap) { cnew[i].j[cnew[i].n]=j; cnew[i].xi[cnew[i].n++]=xi; } }
static double wrapy(double dy) { if (dy > 0.5*Ly) dy -= Ly; else if (dy < -0.5*Ly) dy += Ly; return dy; }

static inline void contact(int i, int jid, double nxn, double nyn, double ov, double rj, double vjx, double vjy, double wj,
                           double meff, double muc, double bfac, double *Fx, double *Fy, double *Ft_out, double *Fn_out, int *slid) {
    double tx = -nyn, ty = nxn;
    double dvx = vx[i] - vjx, dvy = vy[i] - vjy;
    double vn = -(dvx * nxn + dvy * nyn);
    double vt = dvx * tx + dvy * ty - (w[i] * r[i] + wj * rj);
    double gn = 2.0 * bfac * sqrt(kn * meff);
    double Fn = kn * ov + gn * vn; if (Fn < 0) Fn = 0;
    double kt = ktr * kn;
    double xi = find_xi(i, jid) + vt * dt;
    double Ft = -kt * xi, Fmax = muc * Fn;
    *slid = 0;
    if (fabs(Ft) > Fmax) { Ft = (Ft > 0 ? Fmax : -Fmax); xi = -Ft / kt; *slid = 1; }
    store_xi(i, jid, xi);
    *Fx = Fn * nxn + Ft * tx; *Fy = Fn * nyn + Ft * ty; *Ft_out = Ft; *Fn_out = Fn;
}

static void step_forces(int do_acc, double yL, double yR) {
    for (int i=0;i<N;i++) { fx[i]=0; fy[i]=0; tq[i]=0; cnew[i].n=0; }
    for (int c=0;c<ncx*ncy;c++) head[c]=-1;
    for (int i=0;i<N;i++) {
        int cx=(int)floor(x[i]/csz); if (cx<0) cx=0; if (cx>=ncx) cx=ncx-1;
        int cy=(int)floor(y[i]/csz); if (cy<0) cy=0; if (cy>=ncy) cy=ncy-1;
        int c=cy*ncx+cx; nxt[i]=head[c]; head[c]=i;
    }
    for (int i=0;i<N;i++) {
        int cx=(int)floor(x[i]/csz); if (cx<0) cx=0; if (cx>=ncx) cx=ncx-1;
        int cy=(int)floor(y[i]/csz); if (cy<0) cy=0; if (cy>=ncy) cy=ncy-1;
        for (int dy=-1;dy<=1;dy++) {
            int yy=(cy+dy+ncy)%ncy;
            for (int dx=-1;dx<=1;dx++) {
                int xx=cx+dx; if (xx<0||xx>=ncx) continue;
                for (int j=head[yy*ncx+xx]; j>=0; j=nxt[j]) if (j>i) {
                    double ddx=x[i]-x[j], ddy=wrapy(y[i]-y[j]), rs=r[i]+r[j], d2=ddx*ddx+ddy*ddy;
                    if (d2>=rs*rs) continue;
                    double dist=sqrt(d2), nxn=ddx/dist, nyn=ddy/dist, meff=m[i]*m[j]/(m[i]+m[j]);
                    double Fx,Fy,Ft,Fn; int slid;
                    contact(i, j, nxn, nyn, rs-dist, r[j], vx[j], vy[j], w[j], meff, mu, bfac_pp, &Fx, &Fy, &Ft, &Fn, &slid);
                    fx[i]+=Fx; fy[i]+=Fy; fx[j]-=Fx; fy[j]-=Fy; tq[i]-=r[i]*Ft; tq[j]-=r[j]*Ft;
                    if (do_acc) sum_Nc += 1.0;
                }
            }
        }
        double Fx,Fy,Ft,Fn,ov; int slid;
        /* Left wall x=0 at -vw: pulls grain DOWN (Fy < 0) */
        ov = r[i] - x[i];
        if (ov > 0) {
            contact(i,-1,1,0,ov,0,0,-vw,0,m[i],muw,bfac_w,&Fx,&Fy,&Ft,&Fn,&slid);
            fx[i]+=Fx; fy[i]+=Fy; tq[i]-=r[i]*Ft;
            if (do_acc) { sum_Fn+=Fn; sum_Ft+=(-Fy); sum_slid+=slid; sum_wc+=1.0; }
        }
        /* Right wall x=W at +vw: pulls grain UP (Fy > 0) */
        ov = r[i] - (W - x[i]);
        if (ov > 0) {
            contact(i,-2,-1,0,ov,0,0,+vw,0,m[i],muw,bfac_w,&Fx,&Fy,&Ft,&Fn,&slid);
            fx[i]+=Fx; fy[i]+=Fy; tq[i]-=r[i]*Ft;
            if (do_acc) { sum_Fn+=Fn; sum_Ft+=(+Fy); sum_slid+=slid; sum_wc+=1.0; }
        }
        if (rwall > 0) {
            double sp = 2.0 * rwall;
            int nb = (int)round(Ly / sp); sp = Ly / nb;
            for (int side=0;side<2;side++) {
                double xw = side ? W : 0.0;
                double vwy = side ? +vw : -vw;
                double yoff = side ? yR : yL;
                if (fabs(x[i]-xw) > r[i]+rwall) continue;
                for (int k=0;k<nb;k++) {
                    double yk = fmod((k+0.5)*sp + yoff, Ly); if (yk < 0) yk += Ly;
                    double dx = x[i]-xw, dy = wrapy(y[i]-yk), rs = r[i]+rwall, d2 = dx*dx+dy*dy;
                    if (d2 >= rs*rs) continue;
                    double dist = sqrt(d2);
                    contact(i,-10-2*k-side,dx/dist,dy/dist,rs-dist,rwall,0,vwy,0,m[i],muw,bfac_w,&Fx,&Fy,&Ft,&Fn,&slid);
                    fx[i]+=Fx; fy[i]+=Fy; tq[i]-=r[i]*Ft;
                    if (do_acc) { sum_Fn+=fabs(Fx); sum_Ft+=(side ? Fy : -Fy); sum_slid+=slid; sum_wc+=1.0; }
                }
            }
        }
    }
    if (do_acc) {
        acc_steps++;
        for (int i=0;i<N;i++) {
            double dw = x[i] < W - x[i] ? x[i] : W - x[i];
            double sgn = (x[i] < 0.5*W) ? -1.0 : +1.0; /* wall moves in direction sgn*vw */
            if (dw < 1.0 + rwall) { sum_vw1 += sgn * vy[i]; sum_sp1 += (-w[i]*r[i]); cnt_vw1 += 1.0; }
            else if (dw < 2.0 + rwall) { sum_vw2 += sgn * vy[i]; cnt_vw2 += 1.0; }
            int b = (int)(dw); if (b >= 0 && b < 10) { sum_vprof[b] += sgn * vy[i]; cnt_vprof[b] += 1.0; }
        }
    }
    CList *tmp=cold; cold=cnew; cnew=tmp;
}

int main(int argc, char **argv) {
    if (argc < 10) { fprintf(stderr, "usage: couette_kappa muw mu Ifac phi vw W Ly kn seed [rwall]\n"); return 1; }
    muw=atof(argv[1]); mu=atof(argv[2]); Ifac=atof(argv[3]); double phi=atof(argv[4]);
    vw=atof(argv[5]); W=atof(argv[6]); Ly=atof(argv[7]); kn=atof(argv[8]); int seed=atoi(argv[9]);
    if (argc > 10) rwall=atof(argv[10]);

    rng_s ^= (unsigned long long)seed * 0x9E3779B97F4A7C15ULL;
    for (int k=0;k<20;k++) urand();
    double Weff = W - 2.0*rwall;
    N = (int)round(phi * Weff * Ly / (M_PI * 0.25));
    x=calloc(N,8); y=calloc(N,8); vx=calloc(N,8); vy=calloc(N,8); w=calloc(N,8);
    fx=calloc(N,8); fy=calloc(N,8); tq=calloc(N,8); r=calloc(N,8); m=calloc(N,8); I=calloc(N,8);
    cold=calloc(N,sizeof(CList)); cnew=calloc(N,sizeof(CList));
    double rho=4.0/M_PI, mmin=1e9, area=0;
    for (int i=0;i<N;i++) {
        clist_init(&cold[i],16); clist_init(&cnew[i],16);
        r[i]=0.5*(1.0+polyd*(2*urand()-1)); m[i]=rho*M_PI*r[i]*r[i];
        area += M_PI*r[i]*r[i];
    }
    double sc = sqrt(phi * Weff * Ly / area);
    for (int i=0;i<N;i++) { r[i]*=sc; m[i]*=sc*sc; I[i]=Ifac*0.5*m[i]*r[i]*r[i]; if (m[i]<mmin) mmin=m[i]; }

    /* Place with shrunk radii then grow to target phi to avoid any overlap explosion */
    int nx = (int)ceil(sqrt(N * Weff / Ly)), ny = (N + nx - 1) / nx;
    double *r_tgt = malloc(N*8);
    for (int i=0;i<N;i++) {
        r_tgt[i] = r[i]; r[i] *= 0.7;
        int ix = i % nx, iy = i / nx;
        x[i] = rwall + 0.6 + (Weff - 1.2) * (ix + 0.5) / nx + 0.05*(urand()-0.5);
        y[i] = Ly * (iy + 0.5) / ny + 0.05*(urand()-0.5);
        if (y[i] < 0) y[i] += Ly; if (y[i] >= Ly) y[i] -= Ly;
    }
    double le=log(e_pp), bf=-le/sqrt(M_PI*M_PI+le*le); bfac_pp=bf; bfac_w=bf;
    double tc = M_PI / (sqrt(kn/(0.5*mmin)) * sqrt(1-bf*bf));
    dt = tc / 20.0;
    csz = 1.0+polyd+0.15; ncy=(int)floor(Ly/csz); if (ncy<3) ncy=3;
    csz = Ly / ncy; ncx = (int)ceil((W+2)/csz);
    head=malloc(sizeof(int)*ncx*ncy); nxt=malloc(sizeof(int)*N);

    /* Gently grow radii over 2.0 time units */
    double vw_save = vw; vw = 0.0;
    int ngrow = (int)(2.0 / dt);
    for (int s=0;s<ngrow;s++) {
        double f = 0.7 + 0.3 * (double)(s+1) / ngrow;
        for (int i=0;i<N;i++) r[i] = r_tgt[i] * f;
        step_forces(0, 0, 0);
        for (int i=0;i<N;i++) {
            vx[i]=(vx[i]+fx[i]/m[i]*dt)*0.98; vy[i]=(vy[i]+fy[i]/m[i]*dt)*0.98; w[i]*=0.98;
            x[i]+=vx[i]*dt; y[i]+=vy[i]*dt;
            if (y[i]<0) y[i]+=Ly; if (y[i]>=Ly) y[i]-=Ly;
        }
    }
    for (int i=0;i<N;i++) { r[i] = r_tgt[i]; vx[i]=0.2*(urand()-0.5); vy[i]=0.2*(urand()-0.5); w[i]=0; cold[i].n=0; }

    /* Shear: warmup 8.0 time units, then measure over 16.0 time units (16*vw wall slide!) */
    vw = vw_save;
    double yL = 0, yR = 0;
    int nwarm = (int)(8.0 / dt), nmeas = (int)(16.0 / dt);
    for (int s=0;s<nwarm+nmeas;s++) {
        int do_acc = (s >= nwarm) && (s % 5 == 0);
        step_forces(do_acc, yL, yR);
        yL -= vw * dt; yR += vw * dt;
        for (int i=0;i<N;i++) {
            vx[i]+=fx[i]/m[i]*dt; vy[i]+=fy[i]/m[i]*dt; w[i]+=tq[i]/I[i]*dt;
            x[i]+=vx[i]*dt; y[i]+=vy[i]*dt;
            if (y[i]<0) y[i]+=Ly; if (y[i]>=Ly) y[i]-=Ly;
        }
    }
    double v1 = (cnt_vw1 > 0) ? (sum_vw1 / cnt_vw1) / vw : 0.0;
    double v2 = (cnt_vw2 > 0) ? (sum_vw2 / cnt_vw2) / vw : 0.0;
    double sp1 = (cnt_vw1 > 0) ? (sum_sp1 / cnt_vw1) / vw : 0.0;
    double mu_eff = (sum_Fn > 0) ? (sum_Ft / sum_Fn) : 0.0;
    double slid_sh = (sum_wc > 0) ? (sum_slid / sum_wc) : 0.0;
    double Z = (acc_steps > 0) ? (2.0 * sum_Nc / (acc_steps * N)) : 0.0;
    double Nf = (acc_steps > 0) ? (sum_Fn / (acc_steps * 2.0 * Ly)) : 0.0;
    printf("muw=%.2f mu=%.2f Ifac=%5.0f phi=%.3f vw=%.2f rw=%.2f | v1/vw=%.3f v2/vw=%.3f sp1/vw=%.3f | mu_eff=%.3f slid=%.2f Z=%.2f Nf=%6.2f\n",
           muw, mu, Ifac, phi, vw, rwall, v1, v2, sp1, mu_eff, slid_sh, Z, Nf);
    return 0;
}
