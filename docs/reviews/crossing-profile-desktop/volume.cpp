#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <STEPControl_Reader.hxx>
#include <iomanip>
#include <iostream>
int main(int argc,char **argv){
 if(argc!=2)return 2;
 STEPControl_Reader r; if(r.ReadFile(argv[1])!=IFSelect_RetDone||!r.TransferRoots())return 1;
 auto s=r.OneShape();
 for(auto tol:{1e-5,1e-8,1e-10}){GProp_GProps p; auto err=BRepGProp::VolumePropertiesGK(s,p,tol,true,true);std::cout<<std::setprecision(16)<<tol<<' '<<err<<' '<<p.Mass()<<"\n";}
}
