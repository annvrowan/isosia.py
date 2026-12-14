

int compare_values(const void *elem1, const void *elem2)
{

  sortarraytype *i1,*i2;
  i1 = (sortarraytype*)elem1;
  i2 = (sortarraytype*)elem2;
  if (i1->value < i2->value) return 1; 
  else if (i1->value == i2->value) return 0;
  else return -1;

}


void get_discharge(celltype **cells,meshtype *mesh,double dt,sortarraytype *sortarray)
{

  /*Route this step's melt water downhill over the ice surface and compute discharge Qw.
    Cells are visited from the highest head to the lowest, so every cell has received all
    the water from upstream before it passes its own water on. (Before spm-3.5.3 this
    was one sweep in array order, so water moved through the whole domain in one step
    towards +x/+y but only one cell per step towards -x/-y.)*/

  int i,j,k,n,ii,jj;
  double vout,w;
  int di[4] = {0,0,-1,1};
  int dj[4] = {-1,1,0,0};

  int nx = (*mesh).nx;
  int ny = (*mesh).ny;
  double dx = (*mesh).dx;
  double dy = (*mesh).dy;
  double spy = 365.25*24.0*3600.0;
  double minice = 10.0;

  /*head (ice surface) and this step's water input*/
  n = 0;
  for (i=0;i<ny;i++) { 
    for (j=0;j<nx;j++) {
      cells[i][j].Hgw = cells[i][j].topice;
      if (cells[i][j].ice > minice) {
	cells[i][j].Qstack = cells[i][j].water*dt;
	sortarray[n].ii = i;
	sortarray[n].jj = j;
	sortarray[n].value = cells[i][j].Hgw;
	n += 1;
      }
      else {
	cells[i][j].Qstack = 0.0;
	cells[i][j].Qw = 0.0;
      }
    }
  }

  /*highest head first*/
  qsort(sortarray,n,sizeof(sortarraytype),compare_values);

  for (k=0;k<n;k++) {
    i = sortarray[k].ii;
    j = sortarray[k].jj;

    /*share the water among lower neighbours in proportion to Kgw times the head drop*/
    vout = 0.0;
    for (int m=0;m<4;m++) {
      ii = i+di[m]; jj = j+dj[m];
      if ((ii < 0)||(ii >= ny)||(jj < 0)||(jj >= nx)) continue;
      if (cells[ii][jj].Hgw < cells[i][j].Hgw) vout += cells[ii][jj].Kgw*(cells[i][j].Hgw - cells[ii][jj].Hgw);
    }
    if (vout > 0.0) {
      for (int m=0;m<4;m++) {
	ii = i+di[m]; jj = j+dj[m];
	if ((ii < 0)||(ii >= ny)||(jj < 0)||(jj >= nx)) continue;
	if (cells[ii][jj].Hgw < cells[i][j].Hgw) {
	  w = cells[i][j].Qstack*cells[ii][jj].Kgw*(cells[i][j].Hgw - cells[ii][jj].Hgw)/vout;
	  /*water that leaves the ice (to a cell with ice <= minice) leaves the system, as before*/
	  if (cells[ii][jj].ice > minice) cells[ii][jj].Qstack += w;
	}
      }
    }

    cells[i][j].Qw = dx*dy/(spy*dt)*cells[i][j].Qstack;  /*m3 pr. sec*/ 
  }

  /*nothing carries over to the next step*/
  for (k=0;k<n;k++) cells[sortarray[k].ii][sortarray[k].jj].Qstack = 0.0;

}

void glacial_hydrology_old(celltype **cells,meshtype *mesh,iproptype iprop,hwproptype hwprop)
{

  int i,j;
  int nx = (*mesh).nx;
  int ny = (*mesh).ny;
  int nice;
  double dx = (*mesh).dx;
  double dy = (*mesh).dy;
  double dl = sqrt(dx*dy);

  double spy = 365.25*24.0*3600.0;
  double g = (*mesh).gravity;
  double rho = iprop.rho;
  double Lh = iprop.latentheat;
  double S0 = hwprop.S0;
  double A0 = hwprop.A0;
  double kh = hwprop.kh;
  double ds = hwprop.ds; 
  double ss0 = hwprop.ss0; 
  double h0 = hwprop.h0;
  double kmin = hwprop.kmin; 
  double Ls = hwprop.Ls; /*cavity spacing*/ 
  double Lc = hwprop.Lc; /*channel spacing*/
  double alpha = hwprop.alpha;
  double minqw = hwprop.minqw;
  double B = 73.3e6;
  double sslope,hs;
  double meante = 0.0;
  double meanwater = 0.0;
  double meansliding = 0.0;
  double temp;
  double te_s = 0.0;
  double te_c = 0.0;
 
  

#pragma omp parallel shared(cells) private(i,j,sslope,hs,temp,te_s,te_c) firstprivate(nx,ny,dx,dy,dl,rho,g,h0,kh,ds,ss0,B,alpha,kmin,spy,Ls,Lc,Lh,S0,A0,minqw)
  {


    /*compute steady state efffective pressure in cavities and channels*/
#pragma omp for schedule(static)
    for (i=0;i<ny;i++) {
      for (j=0;j<nx;j++) { 
	cells[i][j].qw = cells[i][j].Qw/dl; /*m2 pr. sec*/
	if (cells[i][j].qw < minqw) cells[i][j].qw = minqw;
	cells[i][j].psi = rho*g*(cells[i][j].tslope+1.0e-3); /*kg m-2 s-2*/
	cells[i][j].mw = cells[i][j].qw*cells[i][j].psi/(rho*Lh); /*m s-1*/
 
	if ((cells[i][j].ice > 10.0)&&(cells[i][j].margin < 0)) { 
 
	  /*cavity length and pressure*/
	  sslope = cells[i][j].slidingslope; 
	  if (sslope <= ss0) hs = kh*exp(sslope/ds)+h0;
	  else hs = Ls*sslope;
  
	  /*cavity size and steady state effective pressure*/
	  cells[i][j].S = pow(Ls*cells[i][j].qw/(kmin*sqrt(cells[i][j].psi)),0.8)/(alpha*hs);
	  if (cells[i][j].S < S0) cells[i][j].S = S0;
	  if (cells[i][j].S > Ls) cells[i][j].S = Ls;
	  cells[i][j].SLf = cells[i][j].S/Ls;
	  temp = (cells[i][j].sliding*hs)/spy;
	  te_s = 1.0/(rho*g)*B*pow(16.0/(2.0*pi)*temp/pow(cells[i][j].S,2.0),1.0/3.0); 

	  /*channel cross section and steady-state effective pressure*/ 
	  cells[i][j].Ac = pow(Lc*cells[i][j].qw/(kmin*sqrt(cells[i][j].psi)),0.8);
	  temp =  Lc*cells[i][j].mw;
	  te_c = 1.0/(rho*g)*3.0*B*pow(temp/(2.0*(cells[i][j].Ac+A0)),1.0/3.0); 
 
	  /*if cavity drained*/	  
	  if (te_s > te_c) {
	    cells[i][j].te = te_s;
	    cells[i][j].hydro = -1;
	  }
	  else {
	    cells[i][j].te = te_c;
	    cells[i][j].hydro = 1;
	  }

	  /*limit effective pressure*/
	  if (cells[i][j].te > cells[i][j].tn) cells[i][j].te = cells[i][j].tn;
	  if (cells[i][j].te < 0.01*cells[i][j].tn) cells[i][j].te = 0.01*cells[i][j].tn;
 
	  /*hydrological head*/
          cells[i][j].Hgw = cells[i][j].bed + cells[i][j].tn - cells[i][j].te;

	  /*water pressure*/
	  cells[i][j].Pw = cells[i][j].tn - cells[i][j].te;

	  /*Transmissivity*/
	  cells[i][j].Kgw = kmin;

	}
	else { 
	  cells[i][j].Hgw = cells[i][j].bed;
	  cells[i][j].te = 0.01*cells[i][j].tn;
	  cells[i][j].S = 0.0;
	  cells[i][j].SLf = 0.0;
	  cells[i][j].hydro = 0;
	}
      }
    } 

  }/*pragma*/

  /*compute mean effective pressure*/
  nice = 1;
  for (i=0;i<ny;i++) {
    for (j=0;j<nx;j++) {
	meante += cells[i][j].te;
	meanwater += cells[i][j].water;
	meansliding += cells[i][j].sliding;
	nice += 1;
    }
  }
  meante /= (double)(nice);
  meanwater /= (double)(nice);
  meansliding /= (double)(nice);
  (*mesh).meante = meante;

}/*void*/



