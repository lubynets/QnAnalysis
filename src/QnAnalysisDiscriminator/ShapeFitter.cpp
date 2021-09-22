#include "ShapeFitter.hpp"

#include "TMatrixD.h"
#include "TFitResult.h"

#include <array>

ShapeFitter::ShapeFitter(TH1F* histo)
{
  histo_all_ = histo;
}

void ShapeFitter::Fit()
{
  const float left_external = ShapeFitter::mu - 15 * ShapeFitter::sigma;      //TODO make it settable
  const float left_internal = ShapeFitter::mu - 8 * ShapeFitter::sigma;
  const float right_internal = ShapeFitter::mu + 8 * ShapeFitter::sigma;
  const float right_external = ShapeFitter::mu + 15 * ShapeFitter::sigma;

  TH1F* histo_without_peak = ExcludeInterval(histo_all_, left_internal, right_internal);
  
  DefineBckgrFunc(left_external, right_external);
  FitBckgr(histo_without_peak);
  graph_bckgr_ = FuncWithErrors({bckgr_fit_, bckgr_fit_cov_});
  chi2_bckgr_fit_ = bckgr_fit_->GetChisquare() / bckgr_fit_->GetNDF();
  
  histo_sgnl_ = SubtractBckgr(histo_all_, {bckgr_fit_, bckgr_fit_cov_}, left_external, right_external);
  DefineSgnlFunc(histo_sgnl_, left_external, right_external);                 // TODO check if the same ranges as bckgr
  FitSgnl(histo_sgnl_);
  graph_sgnl_ = FuncWithErrors({sgnl_fit_, sgnl_fit_cov_});
  chi2_sgnl_fit_ = sgnl_fit_->GetChisquare() / sgnl_fit_->GetNDF();
  
  DefineAllFunc(left_external, right_external);
  FitAll();
  graph_all_ = FuncWithErrors({all_fit_, all_fit_cov_});
  chi2_all_fit_ = all_fit_->GetChisquare() / all_fit_->GetNDF();
  
  RedefineBckgrAndSgnl(left_external, right_external);
  regraph_bckgr_ = FuncWithErrors({bckgr_refit_, nullptr});
  regraph_sgnl_ = FuncWithErrors({sgnl_refit_, nullptr});  
}

TH1F* ShapeFitter::ExcludeInterval(TH1F* histo, float left, float right) const
{
  TH1F* histo_out = (TH1F*)histo->Clone();
  for(int iBin=histo_out->FindBin(left); iBin<=histo_out->FindBin(right); iBin++)
    histo_out -> SetBinContent(iBin, 0);
  
  return histo_out;
}

TH1F* ShapeFitter::SubtractBckgr(TH1F* histo, std::pair<TF1*, TMatrixDSym*> f_and_cov, float left, float right) const
{
  TH1F* histo_out = (TH1F*)histo->Clone();
  histo_out -> Sumw2();
  histo_out -> Add(f_and_cov.first, -1);
  
  for(int iBin=1; iBin<=histo_out->GetNbinsX(); iBin++)
  {
    if(histo_out->GetBinCenter(iBin)<left || histo_out->GetBinCenter(iBin)>right)
    {
      histo_out->SetBinContent(iBin, 0);
      histo_out->SetBinError(iBin, 0);
    }
    else
    {
      const float eh = histo->GetBinError(iBin);
      double binCenter = histo_out->GetBinCenter(iBin);
      const float ef = EvalError(&binCenter, f_and_cov);
      const float ee = std::sqrt(eh*eh + ef*ef);
      histo_out -> SetBinError(iBin, ee);
    }
  }
      
  return histo_out;
}

float ShapeFitter::EvalError(double* x, std::pair<TF1*, TMatrixDSym*> f_and_cov) const            // add check if npar of func is equal to dim cov
{
  const int Npar = f_and_cov.first->GetNpar();
  TMatrixD dfdp(Npar, 1);
  for(int i=0; i<Npar; i++)
    dfdp[i][0] = f_and_cov.first->GradientPar(i, x);
  
  TMatrixD dfdp_T = dfdp;
  dfdp_T.T();
  
  return std::sqrt((dfdp_T*(*f_and_cov.second)*dfdp)[0][0]);
}

TGraphErrors* ShapeFitter::FuncWithErrors(std::pair<TF1*, TMatrixDSym*> f_and_cov) const
{
  TGraphErrors* graph = new TGraphErrors();
  const int Nsteps = 1000;
  const float left = f_and_cov.first->GetXmin();
  const float right = f_and_cov.first->GetXmax();
  const float step = (right-left)/Nsteps;
  
  double x = left;
  int i = 0;
  while(x<=right)
  {
    const float y = f_and_cov.first->Eval(x);
    float ey;
    if(f_and_cov.second != nullptr)
      ey = EvalError(&x, f_and_cov);
    else
      ey = 0.;
    graph->SetPoint(i, x, y);
    graph->SetPointError(i, 0, ey);
    x += step;
    i++;
  }  
  
  return graph;
}

void ShapeFitter::FitAll()
{
  TFitResultPtr frptr = histo_all_ -> Fit(all_fit_, "RS0");
  *all_fit_cov_ = frptr -> GetCovarianceMatrix();
}

void ShapeFitter::DefineAllFunc(float left, float right)
{
  const int Npar = 12;                                                        // TODO generalize # of parameters
  all_fit_ = new TF1("all_fit", AllShape, left, right, Npar);
  
  const int Npar_bckgr = 4;
  
  for(int i=0; i<Npar_bckgr; i++)
  {
    all_fit_ -> SetParameter(i, bckgr_fit_->GetParameter(i));
    double minlimit, maxlimit;
    bckgr_fit_ -> GetParLimits(i, minlimit ,maxlimit);
    all_fit_ -> SetParLimits(i, minlimit ,maxlimit);
  }
  
  const int Npar_sgnl = 8;
  
  for(int i=0; i<Npar_sgnl; i++)
  {
    all_fit_ -> SetParameter(Npar_bckgr+i, sgnl_fit_->GetParameter(i));
    double minlimit, maxlimit;
    sgnl_fit_ -> GetParLimits(i, minlimit, maxlimit);
    all_fit_ -> SetParLimits(Npar_bckgr+i, minlimit, maxlimit);
  }
  
  all_fit_cov_ = new TMatrixDSym(all_fit_->GetNpar());
}

void ShapeFitter::RedefineBckgrAndSgnl(float left, float right)
{
//   bckgr_refit_ = (TF1*) bckgr_fit_->Clone();                   // FIXME Clone is not working properly (function is cornery)
//   sgnl_refit_ = (TF1*) sgnl_fit_->Clone();
  
  const int Npar_bckgr = bckgr_fit_ -> GetNpar();
  const int Npar_sgnl = sgnl_fit_ -> GetNpar();  
  
  bckgr_refit_ = new TF1("bckgr_refit", BckgrShape, left, right, Npar_bckgr);
  sgnl_refit_ = new TF1("sgnl_refit", SgnlShape, left, right, Npar_sgnl); 

  for(int i=0; i<Npar_bckgr; i++)
    bckgr_refit_ -> SetParameter(i, all_fit_->GetParameter(i));
  
  for(int i=0; i<Npar_sgnl; i++)
    sgnl_refit_ -> SetParameter(i, all_fit_->GetParameter(Npar_bckgr+i));  
}

double AllShape(double* x, double* par)
{
  return BckgrShape(x, par) + SgnlShape(x, &par[4]);          // TODO generalize # of parameters smhw. Maybe with functors? They should have getters...
}

void ShapeFitter::FitBckgr(TH1F* histo)
{
  TFitResultPtr frptr = histo -> Fit(bckgr_fit_, "RS0");
  *bckgr_fit_cov_ = frptr -> GetCovarianceMatrix();
}

void ShapeFitter::DefineBckgrFunc(float left, float right)
{
//   bckgr_fit_ =  new TF1("bckgr_fit", "pol3", left, right);
  const int Npar = 4;
  bckgr_fit_ =  new TF1("bckgr_fit", BckgrShape, left, right, Npar);
  bckgr_fit_cov_ = new TMatrixDSym(bckgr_fit_->GetNpar());
}

double BckgrShape(double* x, double* par)
{
  return par[0] + par[1]*x[0] + par[2]*pow(x[0], 2) + par[3]*pow(x[0], 3);
}

void ShapeFitter::FitSgnl(TH1F* histo)
{
  TFitResultPtr frptr = histo -> Fit(sgnl_fit_, "RS0");
  *sgnl_fit_cov_ = frptr -> GetCovarianceMatrix();
}

// //************* single peak-like function ********************************************************
// void ShapeFitter::DefineSgnlFunc(TH1F* histo, float left, float right)
// {
//   sgnl_fit_ = new TF1("sgnl_fit", "[0]*TMath::Gaus(x-[1], [2], [3])", left, right);
//   sgnl_fit_ -> SetParameter(0, histo->Interpolate(ShapeFitter::mu) / TMath::Gaus(0, 0, ShapeFitter::sigma));
//   sgnl_fit_ -> FixParameter(1, ShapeFitter::mu);
//   sgnl_fit_ -> SetParameter(2, 0.);
//   sgnl_fit_ -> SetParameter(3, ShapeFitter::sigma);  
//   
// //   sgnl_fit_ = new TF1("sgnl_fit", "[0]*TMath::CauchyDist(x-[1], [2], [3])", left, right);
// //   sgnl_fit_ -> SetParameter(0, histo->Interpolate(ShapeFitter::mu) / TMath::CauchyDist(0, 0, ShapeFitter::sigma));
// //   sgnl_fit_ -> FixParameter(1, ShapeFitter::mu);
// //   sgnl_fit_ -> SetParameter(2, 0.);
// //   sgnl_fit_ -> SetParameter(3, ShapeFitter::sigma);
// //    
// //   sgnl_fit_ = new TF1("sgnl_fit", "[0]*TMath::Voigt(x-[1]-[2], [3], [4])", left, right);
// //   sgnl_fit_ -> SetParameter(0, histo->Interpolate(ShapeFitter::mu) / TMath::Voigt(0, ShapeFitter::sigma/2, ShapeFitter::sigma/2));
// //   sgnl_fit_ -> FixParameter(1, ShapeFitter::mu);
// //   sgnl_fit_ -> SetParameter(2, 0);
// //   sgnl_fit_ -> SetParameter(3, ShapeFitter::sigma/2);
// //   sgnl_fit_ -> SetParameter(4, ShapeFitter::sigma/2);
// 
//   sgnl_fit_cov_ = new TMatrixDSym(sgnl_fit_->GetNpar());  
// }
// //************************************************************************************************

//********** two expos and gauss ******************************************************
void ShapeFitter::DefineSgnlFunc(TH1F* histo, float left, float right)
{
  const int Npar = 8;
  
//   MyFunctorShape myfuncsh;
//   sgnl_fit_ = new TF1("sgnl_fit", myfuncsh, left, right, Npar);
  sgnl_fit_ = new TF1("sgnl_fit", SgnlShape, left, right, Npar);
  sgnl_fit_ -> SetParameter(0, histo->Interpolate(ShapeFitter::mu) / TMath::Gaus(0, 0, ShapeFitter::sigma));
  sgnl_fit_ -> FixParameter(1, ShapeFitter::mu);
  sgnl_fit_ -> SetParameter(2, 0);
  sgnl_fit_ -> SetParameter(3, ShapeFitter::sigma);
  const float x_shift = 1.3e-3;     // point where Exp() is pre-defined
  sgnl_fit_ -> SetParameter(4, histo->Interpolate(ShapeFitter::mu - x_shift) / TMath::Exp(-1000*x_shift));
  sgnl_fit_ -> SetParameter(5, histo->Interpolate(ShapeFitter::mu + x_shift) / TMath::Exp(-1000*x_shift));
  sgnl_fit_ -> SetParameter(6, 1000.);
  sgnl_fit_ -> SetParameter(7, -1000.);
    
  sgnl_fit_cov_ = new TMatrixDSym(sgnl_fit_->GetNpar());
}

// double MyFunctorShape::operator()(double* x, double* par)
double SgnlShape(double* x, double* par)
{
  constexpr float x0_internal_ = 0.9e-3;
  constexpr float x0_external_ = 1.3e-3;
  
  const double factor_peak  = par[0];
  const double shift        = par[1]; // to be fixed at real peak position
  const double mu           = par[2]; // expected to be 0
  const double sigma        = par[3];
  const double factor_left  = par[4];
  const double factor_right = par[5];
  const double k_left       = par[6];
  const double k_right      = par[7];
  
  const double xx = x[0] - shift;
  
  auto alpha = [xx]           // fraction of Peak funkcion in transition region
  {
    double ksi = std::abs(xx);
    if(ksi<x0_internal_)
      return 1.;
    else if(ksi>x0_external_)
      return 0.;
    else
      return (x0_external_ - ksi) / (x0_external_ - x0_internal_);
  };
  
  if(xx < -x0_external_)
    return factor_left*TMath::Exp(k_left * xx);
  else if(xx > x0_external_)
    return factor_right*TMath::Exp(k_right * xx);
  else if(std::abs(xx) < x0_internal_)
    return factor_peak*TMath::Gaus(xx, mu, sigma);
  else if(xx>x0_internal_ && xx<x0_external_)
    return alpha()*factor_peak*TMath::Gaus(xx, mu, sigma) + (1 - alpha())*factor_right*TMath::Exp(k_right * xx);
  else if(xx<-x0_internal_ && xx>-x0_external_)
    return alpha()*factor_peak*TMath::Gaus(xx, mu, sigma) + (1 - alpha())*factor_left*TMath::Exp(k_left * xx);
  else
    return 0.;
}
//*************************************************************************************

// //********** two expos and lorentz ****************************************************
// std::pair<TF1*, TMatrixDSym*> ShapeFitter::FitSgnl(TH1F* histo, float left, float right)
// {
//   const int Npar = 8;
//   
//   MyFunctorShape myfuncsh;
//   sgnl_fit_ = new TF1("sgnl_fit", myfuncsh, left, right, Npar);
//   sgnl_fit_ -> SetParameter(0, histo->Interpolate(ShapeFitter::mu) / TMath::CauchyDist(0, 0, ShapeFitter::sigma));
//   sgnl_fit_ -> FixParameter(1, ShapeFitter::mu);
//   sgnl_fit_ -> SetParameter(2, 0);
//   sgnl_fit_ -> SetParameter(3, ShapeFitter::sigma);
//   const float x_shift = 1.3e-3;     // point where Exp() is pre-defined
//   sgnl_fit_ -> SetParameter(4, histo->Interpolate(ShapeFitter::mu - x_shift) / TMath::Exp(-1000*x_shift));
//   sgnl_fit_ -> SetParameter(5, histo->Interpolate(ShapeFitter::mu + x_shift) / TMath::Exp(-1000*x_shift));
//   sgnl_fit_ -> SetParameter(6, 1000.);
//   sgnl_fit_ -> SetParameter(7, -1000.);
//   
//   sgnl_fit_cov_ = new TMatrixDSym(sgnl_fit_->GetNpar());
// }
// 
// double MyFunctorShape::operator()(double* x, double* par)
// {
//   const double factor_peak  = par[0];
//   const double shift        = par[1]; // to be fixed at real peak position
//   const double mu           = par[2]; // expected to be 0
//   const double sigma        = par[3];
//   const double factor_left  = par[4];
//   const double factor_right = par[5];
//   const double k_left       = par[6];
//   const double k_right      = par[7];
//   
//   const double xx = x[0] - shift;
//   
//   auto alpha = [xx]           // fraction of Peak funkcion in transition region
//   {
//     double ksi = std::abs(xx);
//     if(ksi<x0_internal_)
//       return 1.;
//     else if(ksi>x0_external_)
//       return 0.;
//     else
//       return (x0_external_ - ksi) / (x0_external_ - x0_internal_);
//   };
//   
//   if(xx < -x0_external_)
//     return factor_left*TMath::Exp(k_left * xx);
//   else if(xx > x0_external_)
//     return factor_right*TMath::Exp(k_right * xx);
//   else if(std::abs(xx) < x0_internal_)
//     return factor_peak*TMath::CauchyDist(xx, mu, sigma);
//   else if(xx>x0_internal_ && xx<x0_external_)
//     return alpha()*factor_peak*TMath::CauchyDist(xx, mu, sigma) + (1 - alpha())*factor_right*TMath::Exp(k_right * xx);
//   else if(xx<-x0_internal_ && xx>-x0_external_)
//     return alpha()*factor_peak*TMath::CauchyDist(xx, mu, sigma) + (1 - alpha())*factor_left*TMath::Exp(k_left * xx);
//   else
//     return 0.;
// }
// //*************************************************************************************