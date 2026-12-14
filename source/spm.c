const double pi = 3.14159265358979;
const double s_per_y = 3600.0*24.0*365.25;
const double tiny = 1.0e-16;

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <time.h>
#include <omp.h>


typedef struct {
  double x,y;
  double bed,topice,ice,oldice,iniice,snow,topsnow,phi,psi,Cs,isostasy;
  double sedi,dHs,topsedi,Hgw,Pw,rfail,Tair,Ts,Tb,Ta,precip,oro,moist;
  double bsedi,ssedi,msedi,sN10,CNprod,atten,Ka,Kq;
  double Mb,Ms,accrate,smelt,mrate,Kgw,sfac,afac;
  double periglacial_erate,periglacial_erosion;
  double hillslope_erate,hillslope_erosion,weathering,weathering_rate;
  double quarrying_rate,quarrying,abrasion_rate,abrasion;
  double dhdx,dbdx,dhdy,dbdy,dtdx,dtdy,alpha2,curv,bslope,tslope,slidingslope;
  double exx,eyy,exy;
  double te2,td2,te2r,sxx,syy,sxy,szz,sxz,syz;
  double lb,pb,tn,te,ts,tbx,tby,tbz;
  double vb,vx_b,vy_b,vx_d,vy_d,sliding,deformation;
  double dsxxdx,dsyydx,dsxydx,dsxxdy,dsyydy,dsxydy;
  double S,mw,Ac,SLf;
  int hydro,include,avasite,pit;
  int np;
  double cx[4],cy[4],kc[7];
  double water,Qw,Qstack,qw,Qt,streamload;
  int fixflag,ri,rj,nparent,streamorder,inslide,margin;
  int reciever,nne,ne_i[8],ne_j[8],pa_i[8],pa_j[8];
  double wsurf,ndist[8],rdist;

} celltype;

typedef struct {
  double dbdx,dhdx,dtdx,dhdy,alpha2;
  double dH;
  double vx,vrx,vx_s,vx_d,dvx_d,vx_b,ice,vresx;
  double dsxxdx,dsyydx,dsxydx;
  double cx[4],cy[4],kc[7],wx[10];
} hptype;

typedef struct {
  double dbdy,dhdy,dtdy,dhdx,alpha2;
  double dH;
  double vy,vry,vy_s,vy_d,dvy_d,vy_b,ice,vresy;
  double dsxxdy,dsyydy,dsxydy;
  double cx[4],cy[4],kc[7],wy[10];
} vptype;

typedef struct {
  double exy;
} cornertype;

typedef struct {
  int active;
  double x,y,z,bf,bx,by,vx,vy,vz;
  double birthday,age,dl,afac;
  double sedi,N10,erate;
} particletype;


typedef struct {
  int nx,ny,nc;
  int nmoni,slidingmode;
  int dofluvial,doice,dosliding,doperiglacial,doglacialhydrology,doparticles,dodeposit,dodebrisablation;
  int doglacialerosion,doavalanche,doorographic,dohillslope,dohillslopeerosion,dosediment,coldbased;
  int dolandslide,doweathering,doisostasy,docelldata,ncelldata,celldata_i[100],celldata_j[100];
  long stressitt,stressitt_count,veloitt,veloitt_count,hydroitt,nice;
  double dx,dy,hmin,ct,L,H,gravity;
  double maxtime,filetime,maxdt;
  double meanice,maxspeed,maxb,maxs,meanice_b;
  double mean_periglacial_erate,mean_dHs_periglacial,mean_dHs_hillslope,mean_dHs_fluvial;
  double mean_quarrying_rate,mean_abrasion_rate,mean_hillslope_erate,mean_landslide_erate;
  double meanbed,minbed,maxbed,mean_isostasy,meansedi,meante,meanhw,meandhwdt,mean_weatheringrate;
} meshtype;

typedef struct {
  double gamma,gamma0,latentheat,ki,rho,cp;
  double ifac,sfac,vbfac,ap,minefac,maxerate;
  double C,L0,minbeta,mf;
  int maxitt_v,maxitt_s;
} iproptype;

typedef struct {
  int nTemp,nMrate_h,nMrate_T,mtype;
  double lrate,avaslope,avacurv,maxacc,dhice,T0;
  double qb,Ldebris,dL,precip,cp,ch;
  double **Temp,**Mrate_h,**Mrate_T;
} mproptype;

typedef struct {
  double a2w,S0,A0,kh,h0,ds,ss0;
  double kmin,minqw,Ls,Lc,alpha;
} hwproptype;

typedef struct {
  int Nc;
  double Ks,sc,Ke,Kw,Ls,gamma;
  double maxsedi;
} hproptype;

typedef struct {
  int ncall;
  double Te,rho_r,rho_a;
} flexproptype;

typedef struct {
  int npmax;
  int maxp;
  double minice,minsedi,maxsedi;
} parproptype;

typedef struct {
  double pr,rho_s,Dg,kw,tau_c,Kt,Ke;
} fproptype;


typedef struct {
  int nT0;
  double rho_b,rho_s,Ke;
  double maxsedi,maxice;
  double *T0v,*CiT;
} pgproptype;

typedef struct {
  int ii,jj;
  double value;
} sortarraytype;

#include "periglacial.c"
#include "hillslope.c"
#include "hydrology.c"
#include "inout.c"
#include "glacial.c"
#include "fluvial.c"
#include "flexure.c"
#include "thermal.c"
#include "particles.c"

void get_gradients(celltype **cells,hptype **hp,vptype **vp,meshtype *mesh)
{

  int i,j;
  double meanbed = 0.0;
  double meansedi = 0.0;
  double lmaxbed = -10e3;
  double lminbed = 10e3;
  double maxbed = -10e3;
  double minbed = 10e3;

  int nx = (*mesh).nx;
  int ny = (*mesh).ny;

  double dx = (*mesh).dx;
  double dy = (*mesh).dy;

  double maxb = (*mesh).maxb;
  double maxs = (*mesh).maxs;


#pragma omp parallel shared(cells,vp,hp,meanbed,minbed,maxbed) private(i,j) firstprivate(nx,ny,dx,dy,maxs,maxb,lminbed,lmaxbed)
  {

    /*update elevations*/
#pragma omp for schedule(static)
    for (i=0;i<ny;i++) {
      for (j=0;j<nx;j++) {
	cells[i][j].topsedi = cells[i][j].bed + cells[i][j].sedi;
	cells[i][j].topice = cells[i][j].topsedi + cells[i][j].ice;
      }
    }



    /*compute gradients in x dir*/
#pragma omp for schedule(static) nowait
    for (i=0;i<ny;i++) {
      for (j=1;j<nx;j++) {
	hp[i][j].dbdx = (cells[i][j].topsedi-cells[i][j-1].topsedi)/dx;
	hp[i][j].dhdx = (cells[i][j].topice-cells[i][j-1].topice)/dx;
	hp[i][j].dtdx = hp[i][j].dhdx;
	hp[i][j].ice = 0.5*(cells[i][j].ice+cells[i][j-1].ice);
	if (hp[i][j].dbdx < -maxb) hp[i][j].dbdx = -maxb;
	if (hp[i][j].dbdx > maxb) hp[i][j].dbdx = maxb;
	if (hp[i][j].dhdx < -maxs) hp[i][j].dhdx = -maxs;
	if (hp[i][j].dhdx > maxs) hp[i][j].dhdx = maxs;
      }
      hp[i][0].dhdx = hp[i][1].dhdx;
      hp[i][0].dbdx = hp[i][1].dbdx;
      hp[i][0].dtdx = hp[i][1].dtdx;
      
      hp[i][nx].dhdx = hp[i][nx-1].dhdx;
      hp[i][nx].dbdx = hp[i][nx-1].dbdx;
      hp[i][nx].dtdx = hp[i][nx-1].dtdx;

    }

    /*compute gradients in y dir*/
#pragma omp for schedule(static)
    for (i=1;i<ny;i++) {
      for (j=0;j<nx;j++) {
	vp[i][j].dbdy = (cells[i][j].topsedi-cells[i-1][j].topsedi)/dy;
	vp[i][j].dhdy = (cells[i][j].topice-cells[i-1][j].topice)/dy;
	vp[i][j].dtdy = vp[i][j].dhdy;
	vp[i][j].ice = 0.5*(cells[i][j].ice+cells[i-1][j].ice);
	if (vp[i][j].dbdy < -maxb) vp[i][j].dbdy = -maxb;
	if (vp[i][j].dbdy > maxb) vp[i][j].dbdy = maxb;
	if (vp[i][j].dhdy < -maxs) vp[i][j].dhdy = -maxs;
	if (vp[i][j].dhdy > maxs) vp[i][j].dhdy = maxs;
      }
    }
    for (j=0;j<nx;j++) {
      vp[0][j].dhdy = 0.0;
      vp[0][j].dbdy = 0.0;
      vp[0][j].dtdy = 0.0;
      vp[ny][j].dhdy = 0.0;
      vp[ny][j].dbdy = 0.0;
      vp[ny][j].dtdy = 0.0;
      }


#pragma omp for schedule(static) nowait
    for (i=0;i<ny;i++) {
      for (j=0;j<nx;j++) {
	cells[i][j].dhdx = 0.5*(hp[i][j].dhdx+hp[i][j+1].dhdx);
	cells[i][j].dbdx = 0.5*(hp[i][j].dbdx+hp[i][j+1].dbdx);
	cells[i][j].dtdx = 0.5*(hp[i][j].dtdx+hp[i][j+1].dtdx);
      }
    }
#pragma omp for schedule(static)
    for (i=0;i<ny;i++) {
      for (j=0;j<nx;j++) {
	cells[i][j].dhdy = 0.5*(vp[i][j].dhdy+vp[i+1][j].dhdy);
	cells[i][j].dbdy = 0.5*(vp[i][j].dbdy+vp[i+1][j].dbdy);
	cells[i][j].dtdy = 0.5*(vp[i][j].dtdy+vp[i+1][j].dtdy);
	cells[i][j].bslope = sqrt(pow(cells[i][j].dbdx,2.0)+pow(cells[i][j].dbdy,2.0));
	cells[i][j].tslope = sqrt(pow(cells[i][j].dtdx,2.0)+pow(cells[i][j].dtdy,2.0));
	cells[i][j].alpha2 = 0.0; /*pow(cells[i][j].dhdx,2.0)+pow(cells[i][j].dhdy,2.0);*/
	if (cells[i][j].sliding > 1.0e-6) 
	  cells[i][j].slidingslope = -(cells[i][j].dbdx*cells[i][j].vx_b+cells[i][j].dbdy*cells[i][j].vy_b)/cells[i][j].sliding; 
	else cells[i][j].slidingslope = 0.0;
      }
    }

#pragma omp for schedule(static)
    for (i=1;i<ny-1;i++) {
      for (j=1;j<nx-1;j++) {
	cells[i][j].curv = (cells[i][j+1].topice-2.0*cells[i][j].topice+cells[i][j-1].topice)/(dx*dx)+(cells[i+1][j].topice-2.0*cells[i][j].topice+cells[i-1][j].topice)/(dy*dy);
      }
    }


#pragma omp for schedule(static)
    for (i=0;i<ny;i++) {
      for (j=1;j<nx;j++) {
	hp[i][j].dhdy = .5*(cells[i][j-1].dhdy+cells[i][j].dhdy);
	hp[i][j].alpha2 = 0.0;/* pow(hp[i][j].dhdx,2.0)+pow(hp[i][j].dhdy,2.0); */
      }
    }

#pragma omp for schedule(static)
    for (i=1;i<ny;i++) {
      for (j=0;j<nx;j++) {
	vp[i][j].dhdx = .5*(cells[i-1][j].dhdx+cells[i][j].dhdx);
	vp[i][j].alpha2 = 0.0;/*pow(vp[i][j].dhdx,2.0)+pow(vp[i][j].dhdy,2.0);*/
      }
    }


  /*compute mean, min, and max metrics*/
#pragma omp for schedule(static) reduction(+:meanbed) reduction(+:meansedi)
  for (i=0;i<ny;i++) {
    for (j=0;j<nx;j++) {
      meanbed += cells[i][j].bed;
      meansedi += cells[i][j].sedi;
      if (cells[i][j].bed < lminbed) lminbed = cells[i][j].bed;
      if (cells[i][j].bed > lmaxbed) lmaxbed = cells[i][j].bed; 
    }
  }
#pragma omp critical 
      { 
	if (lmaxbed > maxbed) maxbed = lmaxbed; 
	if (lminbed < minbed) minbed = lminbed; 
      }

  }/*pragma*/

  meanbed /= (double)((*mesh).nc);
  meansedi /= (double)((*mesh).nc);
  (*mesh).meanbed = meanbed;
  (*mesh).minbed = minbed;
  (*mesh).maxbed = maxbed;
  (*mesh).meansedi = meansedi;

}/*get_gradients*/




void initialize(celltype **cells,hptype **hp,vptype **vp,cornertype **cp,meshtype *mesh,hwproptype hwprop,char *path,char file[200],FILE *fp)
{

  int i,j;
  int nx = (*mesh).nx;
  int ny = (*mesh).ny;
  double dx = (*mesh).dx;
  double dy = (*mesh).dy;


  printf("nx = %d, ny = %d\n",nx,ny);

  /*read bed topography etc*/
  sprintf(file,"%s/input/meshdata.input",path); /*filename*/
  if ((fp = fopen(file,"rb")) == NULL) {
    printf("Cannot open file : %s/input/meshdata.input\n",path);
    exit(1);
  }
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].bed,sizeof(double),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].ice,sizeof(double),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].sedi,sizeof(double),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].precip,sizeof(double),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].include,sizeof(int),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].mrate,sizeof(double),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].fixflag,sizeof(int),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].phi,sizeof(double),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].CNprod,sizeof(double),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].atten,sizeof(double),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].Ka,sizeof(double),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].Kq,sizeof(double),1,fp);
  for (j=0;j<nx;j++) for (i=0;i<ny;i++) fread(&cells[i][j].Cs,sizeof(double),1,fp);
  fclose(fp);

  /*read cellnumbers for celldata*/
  if ((*mesh).docelldata > 0) {
    sprintf(file,"%s/input/cellnumbers.input",path); /*filename*/
    if ((fp = fopen(file,"rb")) == NULL) {
      printf("Cannot open file : %s/input/cellnumbers.input\n",path);
      exit(1);
    }
    fread(&(*mesh).ncelldata,sizeof(int),1,fp);
    if (((*mesh).ncelldata < 0)||((*mesh).ncelldata > 100)) {
      printf("cellnumbers.input: %d cells, must be 0 to 100\n",(*mesh).ncelldata);
      exit(1);
    }
    for (i=0;i<(*mesh).ncelldata;i++) {
      /*row (y) index then column (x) index, 0-based*/
      fread(&(*mesh).celldata_i[i],sizeof(int),1,fp);
      fread(&(*mesh).celldata_j[i],sizeof(int),1,fp);
      if (((*mesh).celldata_i[i] < 0)||((*mesh).celldata_i[i] >= ny)||((*mesh).celldata_j[i] < 0)||((*mesh).celldata_j[i] >= nx)) {
	printf("cellnumbers.input: cell %d (%d,%d) is outside the grid\n",i,(*mesh).celldata_i[i],(*mesh).celldata_j[i]);
	exit(1);
      }
    }
    fclose(fp);
  }

#pragma omp parallel shared(cells,vp,hp,cp,mesh) private(i,j) firstprivate(nx,ny,dx,dy)
  {

    /*initialize geometry and stress*/
#pragma omp for schedule(static)
    for (i=0;i<ny;i++) {
      for (j=0;j<nx;j++) {
	cells[i][j].te2 = 1.0;
	cells[i][j].te2r = 0.0;
	cells[i][j].td2 = 0.0;
	cells[i][j].exx = 0.0;
	cells[i][j].eyy = 0.0;
	cells[i][j].exy = 0.0;
	cells[i][j].sxx = 0.0;
	cells[i][j].syy = 0.0;
	cells[i][j].sxy = 0.0;
	cells[i][j].szz = 0.0;
	cells[i][j].sxz = 0.0;
	cells[i][j].syz = 0.0;
	cells[i][j].tn = 0.0;
	cells[i][j].pb = 0.0;
	cells[i][j].te = 0.0*cells[i][j].ice;
	cells[i][j].tbx = 0.0;
	cells[i][j].tby = 0.0;
	cells[i][j].tbz = 0.0;
	cells[i][j].ts = 0.0;
	cells[i][j].vb = 0.0;
	cells[i][j].dsxxdx = 0.0;
	cells[i][j].dsyydx = 0.0;
	cells[i][j].dsxydx = 0.0;
	cells[i][j].dsxxdy = 0.0;
	cells[i][j].dsyydy = 0.0;
	cells[i][j].dsxydy = 0.0;
	cells[i][j].cx[0] = 0.0;
	cells[i][j].cx[1] = 0.0;
	cells[i][j].cy[0] = 0.0;
	cells[i][j].cy[1] = 0.0;
	cells[i][j].kc[0] = 0.0;
	cells[i][j].kc[1] = 0.0;
	cells[i][j].kc[2] = 0.0;
	cells[i][j].x = (double)j*dx + 0.5*dx;
	cells[i][j].y = (double)i*dy + 0.5*dy;
	cells[i][j].ssedi = 0.0;
	cells[i][j].bsedi = 0.0;
	cells[i][j].msedi = 0.0;
	cells[i][j].np = 0;
	cells[i][j].topsedi = cells[i][j].bed + cells[i][j].sedi;
	cells[i][j].topice = cells[i][j].topsedi + cells[i][j].ice;
	cells[i][j].oldice = cells[i][j].ice;
	cells[i][j].snow = 0.0;
	cells[i][j].periglacial_erosion = 0.0;
	cells[i][j].quarrying = 0.0;
	cells[i][j].abrasion = 0.0;
 	cells[i][j].weathering = 0.0;
	cells[i][j].weathering_rate = 0.0;
	cells[i][j].sliding = 0.0;
	cells[i][j].vx_d = 0.0;
	cells[i][j].vy_d = 0.0;
	cells[i][j].vx_b = 0.0;
	cells[i][j].vy_b = 0.0;
	cells[i][j].deformation = 0.0;
	cells[i][j].sliding = 0.0;
	cells[i][j].Hgw = cells[i][j].bed;
	cells[i][j].Pw = 0.0;
	cells[i][j].S = 1.0e-3;
	cells[i][j].Ac = 0.0;
	cells[i][j].SLf = 0.0;
	cells[i][j].dbdx = 0.0;
	cells[i][j].dbdy = 0.0;
	cells[i][j].dhdx = 0.0;
	cells[i][j].dhdy = 0.0;
	cells[i][j].bslope = 0.0;
	cells[i][j].tslope = 0.0;
	cells[i][j].isostasy = 0.0;
	cells[i][j].curv = 0.0;
	cells[i][j].Ts = 0.0;
	cells[i][j].Kgw = hwprop.kmin;
	cells[i][j].Mb = 0.0;
	cells[i][j].Ms = 0.0;
	cells[i][j].sfac = 0.0;
	cells[i][j].margin = 0;
	cells[i][j].alpha2 = 0.0;
	cells[i][j].Qstack = 0.0;
	cells[i][j].afac = 0.0;
	cells[i][j].iniice = cells[i][j].ice;
	/*fields that are read (or written to output) before any process sets them (spm-3.5.3 review)*/
	cells[i][j].hillslope_erosion = 0.0;
	cells[i][j].hillslope_erate = 0.0;
	cells[i][j].periglacial_erate = 0.0;
	cells[i][j].periglacial_erosion = 0.0;
	cells[i][j].water = 0.0;
	cells[i][j].Qw = 0.0;
	cells[i][j].qw = 0.0;
	cells[i][j].mw = 0.0;
	cells[i][j].accrate = 0.0;
	cells[i][j].oro = 0.0;
	cells[i][j].sN10 = 0.0;
	cells[i][j].Ta = 0.0;
	cells[i][j].Tb = 0.0;
	cells[i][j].slidingslope = 0.0;
	cells[i][j].Ms = 0.0;
	cells[i][j].smelt = 0.0;
	cells[i][j].Qt = 0.0;
	cells[i][j].streamload = 0.0;
	cells[i][j].rfail = 0.0;
	cells[i][j].hydro = 0;
	cells[i][j].pit = 0;
	cells[i][j].inslide = 0;
      }
    }

    /*initialize*/
#pragma omp for schedule(static)
    for (i=0;i<ny;i++) {
      for (j=0;j<nx+1;j++) {
	hp[i][j].vx = 0.0;
	hp[i][j].vx_s = 0.0;
	hp[i][j].vx_d = 0.0;
	hp[i][j].vx_b = 0.0;
	hp[i][j].dhdx = 0.0;
	hp[i][j].dtdx = 0.0;
	hp[i][j].dbdx = 0.0;
	hp[i][j].dhdy = 0.0;
	hp[i][j].alpha2 = 0.0;
	hp[i][j].dsxxdx = 0.0;
	hp[i][j].dsyydx = 0.0;
	hp[i][j].dsxydx = 0.0;
	hp[i][j].cx[0] = 0.0;
	hp[i][j].cx[1] = 0.0;
	hp[i][j].cy[0] = 0.0;
	hp[i][j].cy[1] = 0.0;
	hp[i][j].kc[0] = 0.0;
	hp[i][j].kc[1] = 0.0;
	hp[i][j].kc[2] = 0.0;
	hp[i][j].wx[0] = 0.0;
	hp[i][j].wx[1] = 0.0;
	hp[i][j].wx[2] = 0.0;
	hp[i][j].wx[3] = 0.0;
	hp[i][j].dH = 0.0;
	hp[i][j].vrx = 0.0;
	hp[i][j].vresx = 0.0;
	hp[i][j].ice = 0.0;
      }
    }	
#pragma omp for schedule(static)
    for (i=0;i<ny+1;i++) {
      for (j=0;j<nx;j++) {
	vp[i][j].vy = 0.0;
	vp[i][j].vy_s = 0.0;
	vp[i][j].vy_d = 0.0;
	vp[i][j].vy_b = 0.0;
	vp[i][j].dhdy = 0.0;
	vp[i][j].dtdy = 0.0;
	vp[i][j].dbdy = 0.0;
	vp[i][j].dhdx = 0.0;
	vp[i][j].alpha2 = 0.0;
	vp[i][j].dsxxdy = 0.0;
	vp[i][j].dsyydy = 0.0;
	vp[i][j].dsxydy = 0.0;
	vp[i][j].cx[0] = 0.0;
	vp[i][j].cx[1] = 0.0;
	vp[i][j].cy[0] = 0.0;
	vp[i][j].cy[1] = 0.0;
	vp[i][j].kc[0] = 0.0;
	vp[i][j].kc[1] = 0.0;
	vp[i][j].kc[2] = 0.0;
	vp[i][j].wy[0] = 0.0;
	vp[i][j].wy[1] = 0.0;
	vp[i][j].wy[2] = 0.0;
	vp[i][j].wy[3] = 0.0;
	vp[i][j].dH = 0.0;
	vp[i][j].alpha2 = 0.0;
	vp[i][j].vry = 0.0;
	vp[i][j].vresy = 0.0;
	vp[i][j].ice = 0.0;
      }
    }	
    

#pragma omp for schedule(static)
    for (i=0;i<ny+1;i++) {
      for (j=0;j<nx+1;j++) {
	cp[i][j].exy = 0.0;
      }
    }
  }/*pragma*/

  (*mesh).meanice_b = 0.0;
  (*mesh).stressitt_count = 1;
  (*mesh).veloitt_count = 1;
  (*mesh).stressitt = 0;
  (*mesh).veloitt = 0;
  (*mesh).mean_isostasy = 0.0;
  (*mesh).hydroitt = 0;


}/*initialize*/


void get_sealevel_temperature(mproptype *mprop,double time)
{

  /*interpolate sealevel temperature*/
  int i;
  double fac;

  i = 0;
  while ((time > (*mprop).Temp[0][i])&&(i < (*mprop).nTemp-1)) i += 1;
  if (i == 0)
    (*mprop).T0 = (*mprop).Temp[1][0];
  else if (time >= (*mprop).Temp[0][(*mprop).nTemp-1])
    (*mprop).T0 = (*mprop).Temp[1][(*mprop).nTemp-1]; /*after the last forcing time: hold the last value (was extrapolated)*/
  else {
    fac = (time - (*mprop).Temp[0][i-1])/((*mprop).Temp[0][i]-(*mprop).Temp[0][i-1]);
    (*mprop).T0 = (1.0-fac)*(*mprop).Temp[1][i-1] + fac*(*mprop).Temp[1][i];
  }

}

void get_surface_temperature(meshtype mesh,mproptype mprop,celltype **cells)
{

  int i,j;
  int nx = mesh.nx;
  int ny = mesh.ny;
  double h;
  double dT = 5.0e-6;

  double lrate = mprop.lrate;
  double T0 = mprop.T0;
  double dhice = mprop.dhice;

  for (i=0;i<ny;i++) {
    for (j=0;j<nx;j++) {

      h = cells[i][j].topsedi + dhice*cells[i][j].ice;
      cells[i][j].Tair = T0 - lrate*h - dT*cells[i][j].x;
      if ((cells[i][j].ice > 10.0)&&(cells[i][j].Tair > 0.0)) cells[i][j].Ts = 0.0;
      else cells[i][j].Ts = cells[i][j].Tair;
  
    }
  }

}


void get_orographic_factor(meshtype mesh,mproptype mprop,celltype **cells)
{

  /*note that this function assumes precipitation from west to east*/
  int i,j,k;
  double gamma;

  int nx = mesh.nx;
  int ny = mesh.ny;
  double dx = mesh.dx;
  double dL = mprop.dL;
  double P0 = mprop.precip;
  double ce = P0;
  double cp = mprop.cp;
  double ch = mprop.ch;
  double M0 = ce/cp;

  int kmax = (int)floor(2.0*dL/((double)dx));

#pragma omp parallel shared(cells) private(i,j,k,gamma) firstprivate(nx,ny,dL,P0,ce,cp,ch,M0,kmax)
  {

    /*loop grid to find orographic factor */
#pragma omp for schedule(static) 
    for (i=0;i<ny;i++) {
      for (j=0;j<nx;j++) {
	cells[i][j].oro = 0.0;
	for (k=1;k<kmax;k++) {
	  if ((j+k) < nx) cells[i][j].oro += exp(-pow((cells[i][j+k].x-cells[i][j].x)/dL,2.0))*(cells[i][j+k].topice-cells[i][j].topice);
	  else if ((j-k) >= 0) cells[i][j].oro += exp(-pow((cells[i][j-k].x-cells[i][j].x)/dL,2.0))*(cells[i][j].topice-cells[i][j-k].topice);
	}
	if (cells[i][j].oro < 0.0) cells[i][j].oro = 0.0;
      }
    }


    /*loop grid to find effects on precipitation */
#pragma omp for schedule(static) 
    for (i=0;i<ny;i++) {
      cells[i][0].moist = M0;
      cells[i][0].precip = P0;
      for (j=1;j<nx;j++) {
	if (cells[i][j].ice > 100.0) gamma = 0.0; else gamma = 1.0;
	cells[i][j].moist = (cells[i][j-1].moist+gamma*ce)/(1.0+cp+ch*cells[i][j].oro);
	if (cells[i][j].moist < 0.0) cells[i][j].moist = 0.0;
	cells[i][j].precip = (cp+ch*cells[i][j].oro)*cells[i][j].moist;
      }
    }

  }
}


int main(int argc,char** argv) {

  char file[200];
  int i,j,nx,ny,nn;
  double dt;
  FILE *fg;
  FILE *fp = NULL;

  long ncascade,ncatchment,npmax,npa,npia,np;
  long **catchment,**cascade,**pindex;;
  long **slist;
  double *W0helper;

  long *indx,*pactive,*pinactive;
  double *Tz;
  double **Tcoef;
  double **al; 

  celltype **cells;
  hptype **hp;
  vptype **vp;
  cornertype **cp;
  particletype *pp;
  sortarraytype *sortarray;
  meshtype mesh;
  iproptype iprop;
  mproptype mprop;
  hwproptype hwprop;
  hproptype hprop;
  fproptype fprop;
  pgproptype pgprop; 
  flexproptype flexprop; 
  parproptype parprop;

  double time = 0.0;
  double ftime = 0.0;
  long step = 0;
  long fnr = 0;
  int Nt = 10; 


  /*Read path to working directory*/
  char *path = (char*) malloc(500*sizeof(char));
  path = argv[1];

  /*number of threads: OpenMP uses OMP_NUM_THREADS if it is set, otherwise the number of cores available*/
  printf("Using %d OpenMP threads\n",omp_get_max_threads());

  printf("******** This is spm-4.0.0  **********\n");

  printf("reading input\n");

  /*read input*/
  printf("  mesh\n");
  mesh = read_mesh(path,file,fp);

  /*read iprop*/
  printf("  iprop\n");
  iprop = read_iprop(path,file,fp);

  /*read mprop*/
  printf("  mprop\n");
  mprop = read_mprop(path,file,fp);

  /*read hwprop*/
  printf("  hwprop\n");
  hwprop = read_hwprop(path,file,fp);

  /*read hprop*/
  printf("  hprop\n");
  hprop = read_hprop(path,file,fp);

  /*read fprop*/
  printf("  fprop\n");
  fprop = read_fprop(path,file,fp);

  /*read flexprop*/
  printf("  flexprop\n");
  flexprop = read_flexprop(path,file,fp);
 
  /*read parprop*/
  printf("  parprop\n");
  parprop = read_parprop(path,file,fp);

  /*read pgprop (only needed, and only read, when periglacial processes are on)*/
  memset(&pgprop,0,sizeof(pgprop));
  if (mesh.doperiglacial > 0) {
    printf("  pgprop\n");
    pgprop = read_pgprop(path,file,fp);
  }

  /*compute and extract*/
  mesh.dx = mesh.L/((double)mesh.nx);
  mesh.dy = mesh.H/((double)mesh.ny);
  nx = mesh.nx;
  ny = mesh.ny; 
  nn = nx*ny;
  /*the first step's mass balance, fluvial and discharge use this dt, but time advances by the dt that
    isosia sets. Starting at maxdt added up to maxdt years of mass balance at t = 0 (spm-3.5.3 review)*/
  dt = 1.0e-3*mesh.maxdt;

  /*Max number of particles*/
  npmax = parprop.npmax;
  np = -1; /*initialize*/
  npa = -1;
  npia = -1;

  
  /*allocate memory*/
  cells = (celltype **) malloc(ny*sizeof(celltype*)); for (i=0;i<ny;i++) cells[i] = (celltype*) malloc(nx*sizeof(celltype));
  hp = (hptype **) malloc(ny*sizeof(hptype*)); for (i=0;i<ny;i++) hp[i] = (hptype*) malloc((nx+1)*sizeof(hptype));
  vp = (vptype **) malloc((ny+1)*sizeof(vptype*)); for (i=0;i<ny+1;i++) vp[i] = (vptype*) malloc(nx*sizeof(vptype));
  cp = (cornertype **) malloc((ny+1)*sizeof(cornertype*)); for (i=0;i<ny+1;i++) cp[i] = (cornertype*) malloc((nx+1)*sizeof(cornertype));
  cascade = (long **) malloc(ny*nx*sizeof(long*)); for (i=0;i<ny*nx;i++) cascade[i] = (long*) malloc(2*sizeof(long));
  catchment = (long **) malloc(ny*nx*sizeof(long*)); for (i=0;i<ny*nx;i++) catchment[i] = (long*) malloc(2*sizeof(long));
  slist = (long **) malloc(ny*nx*sizeof(long*)); for (i=0;i<ny*nx;i++) slist[i] = (long*) malloc(2*sizeof(long));
  W0helper = (double *) malloc(nx*sizeof(double));
  sortarray = (sortarraytype *) malloc(nn*sizeof(sortarraytype));
  pp = (particletype *) malloc(npmax*sizeof(particletype));
  pactive = (long *) malloc(npmax*sizeof(long));
  pinactive = (long *) malloc(npmax*sizeof(long));
  pindex = (long **) malloc(ny*nx*sizeof(long*)); for (i=0;i<ny*nx;i++) pindex[i] = (long*) malloc(parprop.maxp*sizeof(long));


  indx = (long *) malloc(Nt*sizeof(long));
  Tz = (double *) malloc(Nt*sizeof(double));
  Tcoef = (double **) malloc(Nt*sizeof(double*)); for (i=0;i<Nt;i++) Tcoef[i] = (double*) malloc(5*sizeof(double));
  al = (double **) malloc(Nt*sizeof(double*)); for (i=0;i<Nt;i++) al[i] = (double*) malloc(2*sizeof(double));

 
  printf("Initializing...");
  initialize(cells,hp,vp,cp,&mesh,hwprop,path,file,fp);
  printf("done\n");

  /*make neighbor bookkeeping - used e.g. by avalanching*/
  initiate_drainage_info(cells,mesh);

  printf("Writing output #%d...",0);
  write_output(cells,hp,vp,mesh,path,file,fp,0);
  printf("done\n");

  /*report to status*/
  sprintf(file,"%s/status.dat",path); /*filename*/
  if ((fp = fopen(file,"w")) == NULL) {
    printf("Cannot open file : status.dat.\n");
  }
  else {
    fprintf(fp,"%2.4e %2.2f %ld\n",time,100.0*time/mesh.maxtime,fnr);
    fclose(fp);
  }


  /*create output file for time series*/
  sprintf(file,"%s/output/tseries.dat",path);
  if ((fp = fopen(file,"wt")) == NULL) {
    printf("could not open file for writing\n");
    exit(1);
  }
  fclose(fp);

  printf("Enter time loop\n");
  while (time < mesh.maxtime)
    {

      /*climate*/
      get_sealevel_temperature(&mprop,time); 

      /*ice surface and bed temperatures*/
      get_surface_temperature(mesh,mprop,cells);

      /*compute gradients*/
      get_gradients(cells,hp,vp,&mesh);
      
      /*compute orographic factor*/
      if ((mesh.doorographic > 0)&&(step%flexprop.ncall == 0)) get_orographic_factor(mesh,mprop,cells);
      
      /*fluvial transport and erosion*/
      if (mesh.dofluvial > 0) {

	/*update drainage info*/
	if ((step%10 == 0)||(step == 0))  {
	  get_dnetwork(cells,&mesh);
	  get_cascade(cells,mesh,cascade,catchment,&ncascade,&ncatchment); 
	  get_catchment(ncatchment,catchment,cells);
	}

	/*perform fluvial transport and erosion*/
	fluvial_transport(cells,&mesh,fprop,ncascade,cascade,dt);
      }

      /*glacial component*/
      if (mesh.doice > 0) {

	/*update margin index*/
	get_margin(cells,&mesh);

	/*Compute mass balance*/
	accumulation_and_melt(cells,mesh,mprop);
	if (mesh.doavalanche > 0) avalanche(cells,mesh,mprop,sortarray);


	mass_balance(cells,&mesh,iprop,mprop,hwprop,dt);
	
	/*update ice temperatures*/
	if ((step%10 == 0)||(step == 0)) get_thermal(cells,mesh,iprop,mprop,Nt,indx,Tz,Tcoef,al);

	/*glacial hydrology*/
	if (mesh.doglacialhydrology > 0) {

	  /*Compute mean annual discharge of water*/
	  get_discharge(cells,&mesh,dt,sortarray);

	  /*compute effective pressure contact ratio etc*/
	  glacial_hydrology_old(cells,&mesh,iprop,hwprop);

	}
	else { /*no hydrology*/
	  for (i=0;i<ny;i++) {
	    for (j=0;j<nx;j++) {
	      cells[i][j].Pw = 0.8*cells[i][j].ice;
	      cells[i][j].te = 0.2*cells[i][j].ice;
	    }
	  }

	}
	  
	/*Compute ice velocities*/
	isosia(cells,hp,vp,cp,&mesh,iprop);
	
	/*stop if the velocity solver has diverged, instead of carrying on with tiny time steps*/
	if (!(mesh.maxspeed < 1.0e5)) {
	  printf("\nStopped at %.3f yr: max ice speed %.3e m/yr. The velocity solver has diverged. Lower iprop.ifac (and vbfac) and run again.\n",time,mesh.maxspeed);
	  exit(2);
	}

	/*Compute time step length*/
	dt = mesh.ct*mesh.hmin/(mesh.maxspeed+1.0); /*advection*/
	if (dt > mesh.maxdt) dt = mesh.maxdt; /*diffusion*/

	/*Update ice thicknesses*/      
      	get_change(cells,hp,vp,&mesh,dt);

	/*perform glacial erosion*/
	if (mesh.doglacialerosion > 0) 
  glacial_erosion(cells,iprop,&mesh,dt);
  
      }  /*end of glacial component*/


      /*update lagrangian sediment particles*/
      if (mesh.doparticles > 0)
	update_particles(cells,hp,vp,mesh,parprop,hprop,pp,npmax,&np,&npa,&npia,pactive,pinactive,pindex,time,dt);


      /*hillslope sediment production*/
      if (mesh.doweathering > 0)
	weathering(cells,&mesh,hprop,dt);

      /*hillslope sediment production*/
      if (mesh.dohillslopeerosion > 0)
	hillslope_production(cells,hp,vp,&mesh,hprop,dt);

      /*hillslope sediment transport*/
      if ((mesh.dohillslope > 0)&&(mesh.dosediment > 0))
	hillslope_transport(cells,hp,vp,&mesh,hprop,dt);

      /*bedrock landslides*/
      if (mesh.dolandslide > 0) 
	landslide(cells,&mesh,hprop,slist,dt);

      /*periglacial processes*/
      if (mesh.doperiglacial > 0)
	periglacial_nosedi(cells,&mesh,mprop,pgprop,dt);

      /*flexural isostasy*/
      if ((mesh.doisostasy > 0)&&(step%flexprop.ncall == 0)) {
	isostasy3(cells,&mesh,iprop,flexprop,W0helper);
      }


      /*ad hoc handling sediment*/      
      if (mesh.dosediment > 0) {
	for (i=0;i<ny;i++) {
	  for (j=0;j<nx;j++) {
	    if (cells[i][j].sedi > hprop.maxsedi) cells[i][j].sedi = hprop.maxsedi;
	  }
	}
      }
   

      /*boundary conditions - ad hoc*/      
      for (i=0;i<ny;i++) {
	cells[i][0].sedi = 0.0; 
      }

      step += 1;
      time += dt;
      ftime += dt;
      
      /*output data file*/
      if (ftime >= mesh.filetime) {

	fnr += 1;
	write_output(cells,hp,vp,mesh,path,file,fp,fnr);

	if (mesh.doparticles > 0) write_particles(pp,npa,pactive,path,file,fp,fnr);

	ftime -= mesh.filetime; /*keep outputs on the filetime grid (was reset to 0, so each file came up to one step late)*/

	/*report to status*/
	sprintf(file,"%s/status.dat",path);
	if ((fp = fopen(file,"w")) == NULL) {
	  printf("Cannot open file : status.dat.\n");
	}
	else {
	  fprintf(fp,"%2.4e %2.2f %ld\n",time,100.0*time/mesh.maxtime,fnr);
	  fclose(fp);
	}
     
      }

      if (step%mesh.nmoni == 0) {

	sprintf(file,"%s/output/tseries.dat",path);
	if ((fg = fopen(file,"at")) == NULL) {
	  printf("could not open file for writing\n");
	  exit(1);
	}
	fprintf(fg,"%4.4e ",time);
	fprintf(fg,"%4.4e ",dt);
	fprintf(fg,"%4.4e ",mesh.meanice);
	fprintf(fg,"%ld ",mesh.veloitt/mesh.veloitt_count);
	fprintf(fg,"%4.4e ",mesh.maxspeed);
	fprintf(fg,"%4.4e ",mesh.mean_periglacial_erate);
	fprintf(fg,"%4.4e ",mesh.mean_dHs_periglacial);
	fprintf(fg,"%4.4e ",mesh.mean_dHs_hillslope);
	fprintf(fg,"%4.4e ",mesh.mean_quarrying_rate);
	fprintf(fg,"%4.4e ",mprop.T0);
	fprintf(fg,"%4.4e ",0.0); /*column 11: was dtw, which is never set. Kept as 0 so later column numbers don't change*/
	fprintf(fg,"%4.4e ",mesh.meanice_b);
	fprintf(fg,"%ld ",mesh.stressitt/mesh.stressitt_count);
	fprintf(fg,"%4.4e ",mesh.mean_dHs_fluvial);
	fprintf(fg,"%ld ",mesh.nice);
	fprintf(fg,"%4.4e ",mesh.meanbed);
	fprintf(fg,"%4.4e ",mesh.minbed);
	fprintf(fg,"%4.4e ",mesh.maxbed);
	fprintf(fg,"%4.4e ",mesh.mean_hillslope_erate);
	fprintf(fg,"%4.4e ",mesh.mean_landslide_erate);
	fprintf(fg,"%4.4e ",mesh.mean_abrasion_rate);
	fprintf(fg,"%4.4e ",mesh.mean_isostasy);
	fprintf(fg,"%4.4e ",mesh.meansedi);
	fprintf(fg,"%ld ",mesh.hydroitt);
	fprintf(fg,"%4.4e ",mesh.meante);
	fprintf(fg,"%4.4e ",mesh.meanhw);
	fprintf(fg,"%4.4e ",mesh.meandhwdt);
	fprintf(fg,"%4.4e ",mesh.mean_weatheringrate);
	fprintf(fg,"%ld ",np);
	fprintf(fg,"%ld ",npa);
	fprintf(fg,"%ld ",npia);
	
	fprintf(fg,"\n");
	fclose(fg);
	
	mesh.veloitt = 0;
	mesh.veloitt_count = 1;
	mesh.stressitt = 0;
	mesh.stressitt_count = 1;	
      

	/*output celldata*/
	if (mesh.docelldata > 0) {
	  sprintf(file,"%s/output/celldata.dat",path);
	  if ((fg = fopen(file,"at")) == NULL) {
	    printf("could not open file for writing\n");
	    exit(1);
	  }
	  fprintf(fg,"%4.4e ",time);
	  for (i=0;i<mesh.ncelldata;i++) {
	    fprintf(fg,"%4.4e ",cells[mesh.celldata_i[i]][mesh.celldata_j[i]].bed);
	    fprintf(fg,"%4.4e ",cells[mesh.celldata_i[i]][mesh.celldata_j[i]].sedi);
	    fprintf(fg,"%4.4e ",cells[mesh.celldata_i[i]][mesh.celldata_j[i]].Tair);
	    fprintf(fg,"%4.4e ",cells[mesh.celldata_i[i]][mesh.celldata_j[i]].periglacial_erate);
	    fprintf(fg,"%4.4e ",cells[mesh.celldata_i[i]][mesh.celldata_j[i]].periglacial_erosion);
	  }
	  fprintf(fg,"\n");
	  fclose(fg);
	}
	
      }
      

    }/*time*/

  for (i=0;i<ny;i++) free(cells[i]); free(cells);
  for (i=0;i<ny;i++) free(hp[i]); free(hp);
  for (i=0;i<ny+1;i++) free(vp[i]); free(vp);
  for (i=0;i<ny+1;i++) free(cp[i]); free(cp);
  for (i=0;i<ny*nx;i++) free(cascade[i]); free(cascade);
  for (i=0;i<ny*nx;i++) free(catchment[i]); free(catchment);
  for (i=0;i<ny*nx;i++) free(slist[i]); free(slist);

  return 0;


}

