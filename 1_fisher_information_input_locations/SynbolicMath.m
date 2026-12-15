% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all

syms p11 p21 p31 p41 p12 p22 p32 a b c d e f real



%% 3 dof contains omega and mode shape (single mode)
% A=[p11*p31*a, p31*b, 0, p11*b;
%          p21*p31*a, 0, p31*b, p21*b;
%          p31^2*a, 0, 0, 2*p31*b];
     
%% 3 dof contains omega, zeta and mode shape (single mode)
% A=[p11*p31*a, p11*p31*b, p31*c, 0, p11*c;
%          p21*p31*a,  p21*p31*b, 0, p31*c, p21*c;
%          p31^2*a, p31^2*b, 0, 0, 2*p31*c]; 
     
%      A=[p11*p31*a, p11*p31*b, p31*c,        0,          p11*c;
%              p21*p31*a, p21*p31*b,      0,          p31*c,      p21*c;
%              p31*p31*a, p31*p31*b,      0,              0,          2*p31*c]; 

%      A=[p11*p21*a, p11*p21*b, p21*c,     p11*c,          0;
%              p21*p21*a, p21*p21*b,      0,          2* p21*c,      0;
%              p31*p21*a, p31*p21*b,      0,             p31*c,         p21*c]; 

%      A=[p11*p21*a, p11*p21*b, p21*c,     p11*c;
%              p21*p21*a, p21*p21*b,      0,          2* p21*c]; 

% A=[p11*p31*a, p11*p31*b, p31*c, 0, p11*c, 0;
%          p21*p31*a,  p21*p31*b, 0, p31*c, p21*c, 0;
%          p31^2*a, p31^2*b, 0, 0, 2*p31*c, 0;
%          p41*p31*a, p41*p31*b, 0, 0, p41*c, p31*c]; 

     %% 3 dof contains omega and mode shape (multi mode Single actuator)
% A=[p11*p31*a, p31*b, 0, p11*b, p12*p32*c, p32*d, 0, p12*d;
%          p21*p31*a, 0, p31*b, p21*b, p22*p32*c, 0, p32*d, p22*d;
%          p31^2*a, 0, 0, 2*p31*b, p32^2*c, 0, 0, 2*p32*d];

A=[p11*p31*a,  p11*p31*b,      p31*c,      0,              p11*c,         p12*p32*d,    p12*p32*e,      p32*f,      0,          p12*f;
        p21*p31*a,   p21*p31*b,       0,          p31*c,       p21*c,          p22*p32*d,     p22*p32*e,        0,          p32*f,    p22*f;
        p31*p31*a,   p31*p31*b,       0,              0,           2*p31*c,       p32*p32*d,     p32*p32*e,        0,             0,         2*p32*f];
    
    
    %% 3 dof contains omega, zeta and mode shape (multi actuator and single mode)
    
    A1=[p11*p31*a, p11*p31*b, p31*c,        0,          p11*c;
             p21*p31*a, p21*p31*b,      0,          p31*c,      p21*c;
             p31*p31*a, p31*p31*b,      0,              0,          2*p31*c]; 
         
%    A2=[p11*p21*d, p11*p21*e, p21*f,     p11*f,          0;
%              p21*p21*d, p21*p21*e,      0,          2* p21*f,      0;
%              p31*p21*d, p31*p21*e,      0,             p31*f,         p21*f]; 

  A2=[p11*p21*a, p11*p21*b, p21*c,     p11*c,          0;
             p21*p21*a, p21*p21*b,      0,          2* p21*c,      0;
             p31*p21*a, p31*p21*b,      0,             p31*c,         p21*c]; 
         
%          A=A1+A2;

% Fish=A'*A;
% Fish=A*A';

Fish=A2*A1';

 Trace=trace(Fish)

Deter=det(Fish)

% eigval = eig(Fish)

