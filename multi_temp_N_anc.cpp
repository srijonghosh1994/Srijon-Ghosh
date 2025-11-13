      #include <iostream>
      #include <ios>
      #include <iomanip>
      #include <random>
      #include <fstream>
      #include <stdio.h>
      #include <math.h>
      #include <complex>
      #include <cmath>
      #include <stdlib.h>
      #include <armadillo>
      #include <cstdlib>
      #include <nlopt.hpp>
      #include <set>
      #include <vector>
      #include "/Users/srij07/Downloads/QIClib-1.0.3/include/QIClib"


      using namespace std;
      using namespace arma;
      using namespace qic;




      cx_mat thermal_map (cx_mat rho, cx_mat Hs, double t_se, double temp, cx_mat sp, cx_mat sn)
      {

        double n = 1.0/(exp(1.0/temp)-1.0);
        double gamma = 1.0;
        cx_mat Iden(2,2,fill::eye);
        complex<double> ii(0,1);

        //check_1
        cx_mat u_rot = tensor(expmat((ii*Hs*t_se)),Iden);
        cx_mat rho_rot = u_rot*rho*u_rot.t();

        cx_vec rho_vec = vectorise (rho);




        cx_mat D_plus = kron(kron(sp,Iden),kron(sp,Iden)) - 0.5*(kron(kron(Iden,Iden),kron(sp.t(),Iden)*kron(sp,Iden)) + kron((kron(sp.t(),Iden)*kron(sp,Iden)),kron(Iden,Iden)));
        cx_mat D_minus = kron(kron(sn,Iden),kron(sn,Iden)) - 0.5*(kron(kron(Iden,Iden),kron(sn.t(),Iden)*kron(sn,Iden)) + kron((kron(sn.t(),Iden)*kron(sn,Iden)),kron(Iden,Iden)));



        cx_mat total_L = gamma*(n+1)*D_minus + gamma*n*D_plus;

        cx_mat exp_L_se  = expmat(total_L*t_se);




        cx_mat output_vec_rho = exp_L_se*rho_vec;


        // cx_mat output_state = reshape(output_vec_rho,4,4);
        return reshape(output_vec_rho,4,4);
        // return u_rot.t()*output_state*u_rot;



}



cx_mat fin_anc(int no_of_ancilla, cx_mat rho_sys_1, cx_mat rho_sys_2, cx_mat down, cx_mat uni_sa1, cx_mat uni_sa2, cx_mat Hs_1,cx_mat Hs_2, double t_se, double t_sa1, double t_sa2,cx_mat sp,cx_mat sn,double Temp1, double Temp2,double theta)
{

    cx_mat rho_anc_step_2_final(2,2,fill::zeros);
    cx_mat Sx(2,2,fill::zeros);
    Sx(0,1)=1.0;
    Sx(1,0)=1.0;
    complex<double> ii(0,1);
    cx_mat rho_anc_step_2_final_n_1(2,2,fill::zeros);
    cx_mat rho_anc_step_2_final_n_2(2,2,fill::zeros);
    cx_mat rho_anc_step_2_final_n_3(2,2,fill::zeros);
    cx_mat rho_anc_step_2_final_n_4(2,2,fill::zeros);
    cx_mat rho_anc_step_2_final_n_5(2,2,fill::zeros);
    cx_mat rho_anc_step_2_final_n_6(2,2,fill::zeros);
    cx_mat rho_anc_step_2_final_n_7(2,2,fill::zeros);
    cx_mat rho_anc_step_2_final_n_8(2,2,fill::zeros);
    cx_mat rho_anc_step_2_final_n_9(2,2,fill::zeros);
    cx_mat rho_anc_step_2_final_n_10(2,2,fill::zeros);

  for(int m = 1; m<=no_of_ancilla; m ++)
  {




    cx_mat rho_step_1 = tensor(rho_sys_1,down);
    cx_mat rho_step_1_evolve = (uni_sa1*rho_step_1*(uni_sa1.t()));



    cx_mat stroboscopic_state_1 = thermal_map(rho_step_1_evolve, Hs_1,t_se, Temp1, sp, sn);
    cx_mat rho_sys_step_1_final = TrX(stroboscopic_state_1,{2});
    cx_mat rho_anc_step_1_final = TrX(stroboscopic_state_1,{1});

    cx_mat unitary_rot = expmat(-ii*Sx*theta);
    cx_mat rho_anc_step_1_final_rot = unitary_rot*rho_anc_step_1_final*unitary_rot.t();

    cx_mat rho_step_2 = tensor(rho_sys_2,rho_anc_step_1_final_rot);
    cx_mat rho_step_2_evolve = (uni_sa2*rho_step_2*(uni_sa2.t()));

    cx_mat stroboscopic_state_2 = thermal_map(rho_step_2_evolve, Hs_2,t_se, Temp2, sp, sn);
    cx_mat rho_sys_step_2_final = TrX(stroboscopic_state_2,{2});

    if(m==1)
    {
    rho_anc_step_2_final_n_1 = TrX(stroboscopic_state_2,{1}); //want this
  }

  if(m==2)
  {
  rho_anc_step_2_final_n_2 = TrX(stroboscopic_state_2,{1}); //want this
}

if(m==3)
{
rho_anc_step_2_final_n_3 = TrX(stroboscopic_state_2,{1}); //want this
}

if(m==4)
{
rho_anc_step_2_final_n_4 = TrX(stroboscopic_state_2,{1}); //want this
}

if(m==5)
{
rho_anc_step_2_final_n_5 = TrX(stroboscopic_state_2,{1}); //want this
}
//
if(m==6)
{
rho_anc_step_2_final_n_6 = TrX(stroboscopic_state_2,{1}); //want this
}
//
//
if(m==7)
{
rho_anc_step_2_final_n_7 = TrX(stroboscopic_state_2,{1}); //want this
}
//
//
if(m==8)
{
rho_anc_step_2_final_n_8 = TrX(stroboscopic_state_2,{1}); //want this
}
//
//
// if(m==9)
// {
// rho_anc_step_2_final_n_9 = TrX(stroboscopic_state_2,{1}); //want this
// }
//
//
// if(m==10)
// {
// rho_anc_step_2_final_n_10 = TrX(stroboscopic_state_2,{1}); //want this
// }


    rho_sys_1 = rho_sys_step_1_final;
    rho_sys_2 = rho_sys_step_2_final;


  //   if(m==no_of_ancilla)
  //   {
  //   rho_anc_step_2_final = TrX(stroboscopic_state_2,{1});
  // }
}

  return tensor(rho_anc_step_2_final_n_1,rho_anc_step_2_final_n_2,rho_anc_step_2_final_n_3,rho_anc_step_2_final_n_4,rho_anc_step_2_final_n_5,rho_anc_step_2_final_n_6,rho_anc_step_2_final_n_7,rho_anc_step_2_final_n_8);


}


cx_mat sld (cx_mat rho, cx_mat drho_T,int m)
{

  vec eigval;
  cx_mat eigvec;
  eig_sym(eigval,eigvec,rho);
  cx_mat sld(m,m,fill::zeros);

  for(int i = 0; i<=m-1; i++)
  {
    for (int j = 0; j<=m-1; j++)
    {

      if((eigval[i]+eigval[j]) >= pow(10,-6))

      {
        complex<double> neu = trace((eigvec.col(j).t())*drho_T* eigvec.col(i));
        complex<double> cons = neu/(eigval[i]+eigval[j]);
        sld = sld + 2.0*cons*(eigvec.col(i)*(eigvec.col(j).t()));


  }
  }
  }

  return sld;

}



      int main()
      {
        // First system then Ancilla
      int no_of_ancilla = 8;
      int m = pow(2,no_of_ancilla);
      double pi = 4.0*atan(1.0);
      double h = 1.0;
      double omega = 1.0;
      double k = 1.0;
      double Temp1 = 2.0;
      double Temp2 = 1.0;
      double delta = 0.001;
      double g = pi;
      double theta = pi/4.0;
      double t_se = 0.5;
      double t_sa1 = 0.5;

      ofstream out1("final_single_shot_rot_pi_4_tsa_1_0pt5_diff_strength_n_8.dat");



      complex<double> ii(0,1);
      cx_mat Sz(2,2,fill::zeros);
      Sz(0,0)=1.0;
      Sz(1,1)=-1.0;
      cx_mat Sx(2,2,fill::zeros);
      Sx(0,1)=1.0;
      Sx(1,0)=1.0;
      cx_mat Sy(2,2,fill::zeros);
      Sy(0,1)=-ii;
      Sy(1,0)=ii;

      cx_mat up(2,2,fill::zeros);
      up(0,0)=1.0;

      cx_mat down(2,2,fill::zeros);
      down(1,1)=1.0;

      cx_mat sp(2,2,fill::zeros);
      sp(0,1)=1.0;

      cx_mat sn(2,2,fill::zeros);
      sn(1,0)=1.0;

      // cx_mat Hs_1 = ((h*omega)/2.0)*(nx1*Sx+ ny1*Sy+ nz1*Sz);
      // cx_mat Hs_2 = ((h*omega)/2.0)*(nx2*Sx+ ny2*Sy+ nz2*Sz);
      cx_mat Hs_1 = ((h*omega)/2.0)*Sz;
      cx_mat Hs_2 = ((h*omega)/2.0)*Sz;


      cx_mat v = h*g*(tensor(sp,sn)+tensor(sn,sp));


      // for(double t_sa1 = 0.0; t_sa1<=1.0; t_sa1 = t_sa1 + 0.01)
      // {
        for (double t_sa2 = 0.0; t_sa2<= 1.0; t_sa2 = t_sa2 +0.01)
        {





      cx_mat uni_sa1 = expmat((-ii*v*t_sa1)/h);
      cx_mat uni_sa2 = expmat((-ii*v*t_sa2)/h);
      cx_mat rho_sys_1 = expmat(-Hs_1/Temp1)/trace(expmat(-Hs_1/Temp1));
      cx_mat rho_sys_2 = expmat(-Hs_2/Temp2)/trace(expmat(-Hs_2/Temp2));
      cx_mat rho_sys_1_per = expmat(-Hs_1/(Temp1+delta))/trace(expmat(-Hs_1/(Temp1+delta)));
      cx_mat rho_sys_2_per = expmat(-Hs_2/(Temp2+delta))/trace(expmat(-Hs_2/(Temp2+delta)));


      cx_mat final_anc_T1T2 = fin_anc(no_of_ancilla, rho_sys_1, rho_sys_2, down, uni_sa1, uni_sa2, Hs_1, Hs_2, t_se, t_sa1, t_sa2, sp, sn, Temp1, Temp2,theta);
      cx_mat final_anc_T1_delta_T2 = fin_anc(no_of_ancilla, rho_sys_1_per, rho_sys_2, down, uni_sa1, uni_sa2, Hs_1, Hs_2, t_se, t_sa1, t_sa2, sp, sn, Temp1+delta, Temp2,theta);
      cx_mat final_anc_T1_T2_delta = fin_anc(no_of_ancilla, rho_sys_1, rho_sys_2_per, down, uni_sa1, uni_sa2, Hs_1, Hs_2, t_se, t_sa1, t_sa2, sp, sn, Temp1, Temp2+delta,theta);



      cx_mat drho_T1 = (final_anc_T1_delta_T2 - final_anc_T1T2)/delta;
      cx_mat drho_T2 = (final_anc_T1_T2_delta - final_anc_T1T2)/delta;

      cx_mat sld1 = sld(final_anc_T1T2,drho_T1,m);
      cx_mat sld2 = sld(final_anc_T1T2,drho_T2,m);

      complex<double> f_11 = trace(final_anc_T1T2*sld1*sld1);
      complex<double> f_22 = trace(final_anc_T1T2*sld2*sld2);
      complex<double> f_12 = 0.5*trace(final_anc_T1T2*((sld1*sld2)+(sld2*sld1)));
      complex<double> f_21 = 0.5*trace(final_anc_T1T2*((sld2*sld1)+(sld1*sld2)));

      // if((real(f_11)*real(f_22) - real(f_12)*real(f_21)) > 1e-5)
      // {
       out1 << t_sa2 << "    " <<  real(f_11)/0.015 << "   " << real(f_22)/0.197 << "     " << log((0.002955)/(real(f_11)*real(f_22))-(real(f_12)*real(f_21))) << "   " << (real(f_11)+real(f_22))/(0.197+0.015) << endl;
      // out2<< t_se<< "    " << t_sa << "    " << (real(f_11)+real(f_22))/(0.016+0.2) << endl;
      // out2 << t_se<< "    " << t_sa << "    " << log((0.0032)/(real(f_11)*real(f_22) - real(f_12)*real(f_21))) << endl;
      // cout << t_se<< "    " << t_sa << "    " << log((0.0032)/(real(f_11)*real(f_22) - real(f_12)*real(f_21))) << endl;

      // cout<< t_se << "     " << t_sa << "    " <<(real(f_11)*real(f_22) - real(f_12)*real(f_21)) <<endl;

      // cout<< t_se << "     " << t_sa << "    " <<  trace(final_anc_T1T2*(sld1*sld2-sld2*sld1)) << endl;
// }
    }
       // out1<<"\n";
      // out1<<"\n";

  }


// }


//For T1 = 2.0, max fisher = 0.016
//For T2 = 1.0, max fisher = 0.2


// #include <iostream>
//       #include <ios>
//       #include <iomanip>
//       #include <random>
//       #include <fstream>
//       #include <stdio.h>
//       #include <math.h>
//       #include <complex>
//       #include <cmath>
//       #include <stdlib.h>
//       #include <armadillo>
//       #include <cstdlib>
//       #include <nlopt.hpp>
//       #include <set>
//       #include <vector>
//       #include "/Users/srij07/Downloads/QIClib-1.0.3/include/QIClib"
//
//
//       using namespace std;
//       using namespace arma;
//       using namespace qic;
//
//
//       int main()
//       {
//         complex<double> ii(0,1);
//           cx_mat A(2,2,fill::zeros);
//           A(0,0) = 2.0;
//           A(0,1) = 1.0+ii*3.0;
//           A(1,0) = 4.0-ii*1.0;
//           A(1,1) = 2.0+ii*5.0;
//
//           cx_vec B(2,fill::zeros);
//           B[0]=1.0+ii*3.0;
//           B[1] = 2.0-ii*5.0;
//
//           cout<< A<< endl;
//           cout<< A.t()<<endl;
//           cout<< A.st()<<endl;
//
//           cout<< B<< endl;
//           cout<< B.t()<<endl;
//           cout<< B.st()<<endl;
//
//       }
