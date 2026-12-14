

double get_periglacial_erosion_rate_int(double T0,pgproptype pgprop)
{

  /*uses linear interpolation*/

  int j;
  double erate=0.0,jfac;

  int nT0 = pgprop.nT0;

  
  j=0;
  while ((pgprop.T0v[j] < T0)&&(j < nT0-1)) j += 1;

  if ((j == 0)||(j == nT0-1)) erate = pgprop.CiT[j];
  else { 
    jfac = (T0-pgprop.T0v[j-1])/(pgprop.T0v[j]-pgprop.T0v[j-1]);
    erate = (1.0-jfac)*pgprop.CiT[j-1] + jfac*pgprop.CiT[j];
  }

  erate *= pgprop.Ke;

  return(erate);

}

void periglacial_nosedi(celltype **cells,meshtype *mesh,mproptype mprop,pgproptype pgprop,double dt)
{

  int i,j;
  double Ts,meanerate=0.0;

  int nx = (*mesh).nx;
  int ny = (*mesh).ny;
  int dosediment = (*mesh).dosediment;

  double lrate = mprop.lrate;
  double T0 = mprop.T0;

  double rho_b = pgprop.rho_b;
  double rho_s = pgprop.rho_s;
  double maxice = pgprop.maxice;
  double maxsedi = pgprop.maxsedi;

#pragma omp parallel shared(cells,pgprop,meanerate) private(i,j,Ts) firstprivate(nx,ny,rho_b,rho_s,dt,lrate,T0,maxsedi,maxice,dosediment)
  {



    /***** loop cells for Erosion *******/
#pragma omp for schedule(static)
    for (i=0;i<ny;i++) {
      for (j=0;j<nx;j++) {
	  Ts = T0 - lrate*cells[i][j].topsedi;
	  /*Ts = cells[i][j].phi + dT;*/
	  if ((cells[i][j].sedi < maxsedi)&&(cells[i][j].ice < maxice)&&(cells[i][j].fixflag <= 0)) cells[i][j].periglacial_erate = get_periglacial_erosion_rate_int(Ts,pgprop);
	  else cells[i][j].periglacial_erate = 0.0;
	  cells[i][j].periglacial_erosion += cells[i][j].periglacial_erate*dt;
	  cells[i][j].bed -= cells[i][j].periglacial_erate*dt;
	  if (dosediment > 0) cells[i][j].sedi += rho_b/rho_s*cells[i][j].periglacial_erate*dt;
	}
      } 
    

    
  /*compute mean erosion rate and transport change*/
#pragma omp for schedule(static) reduction(+:meanerate)
  for (i=0;i<ny;i++) {
    for (j=0;j<nx;j++) {
      meanerate += cells[i][j].periglacial_erate;
    }
  }
#pragma omp single
  {
    meanerate /= (double)((*mesh).nc);
    (*mesh).mean_periglacial_erate = meanerate;
  }


  }

}
