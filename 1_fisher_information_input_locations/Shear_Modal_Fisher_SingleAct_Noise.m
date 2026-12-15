% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all;
close all

%% Excitation data
Force_Amp=100;          %S=input('Force intensity of white noise   ');
Time_Step=0.01;           % dt=input('Time step  ');
Duration=1;             %Duration=input('Time duration  ');
Findx=1;                %Filter index =1 -  use a filter to handle the direct pass-through problem. 

Time_series=(Time_Step:Time_Step:Duration)';
Nt=length(Time_series);

%%      impulse function
forcevec=zeros(Nt,1);
forcevec(1,1)=Force_Amp;

%%

force(1,:)=0;
force(2:Nt+1,1)=Time_series;
force(2:Nt+1,2)=forcevec;
% forcevec=forcevec';

time_final=force(:,1);
force_final=force(:,2);


figure(1)
 plot(time_final, force_final)


Nos_Dof=7;           %no of dof

Mass=2500*ones(1,Nos_Dof);
Mass_Mat=diag(Mass);

Stiff=10^6*5*ones(1,Nos_Dof);

Stiff_Mat=zeros(Nos_Dof);
Stiff_Mat(Nos_Dof,Nos_Dof)=Stiff(Nos_Dof);
Stiff_Mat(Nos_Dof,Nos_Dof-1)=-Stiff(Nos_Dof);
Stiff_Mat(1,1)=Stiff(1)+Stiff(2);
Stiff_Mat(1,2)=-Stiff(2);
for i=2:Nos_Dof-1
    Stiff_Mat(i,i)=Stiff(i)+Stiff(i+1);
    Stiff_Mat(i,i+1)=-Stiff(i+1);
    Stiff_Mat(i,i-1)=-Stiff(i);
end

[Phi,Lambda]=eig(Stiff_Mat,Mass_Mat);
Lambda=diag(Lambda);
Omega=sort(sqrt(Lambda));       %freq in rad/sec
Freq=Omega/2/pi         % freq in hz

[Freq,indx]=sort(Freq,'ascend');
Phi1=zeros(size(Phi));

for i=1:length(Freq); 
    Phi1(:,i)=Phi(:,indx(i)); 
end
Phi=Phi1;           % this produces mass normalized mode shape itself

%damping matrix construction
Damping_Ratio=0.01;
Zeta=Damping_Ratio*ones(1,Nos_Dof) ;      %damping ratios

%% for single ambient noise

[ Mass_global, Stiff_global, Damp_global, Exactphi, Omega_Hz, Normalized_Phi] = M_ShearAssembly(Nos_Dof, Mass, Stiff, Damping_Ratio);

% ambient force amplitude in N
%  Ambient_Force_amp=1*ones(1,Nos_Dof);       % equal force in all dof
  Ambient_Force_amp=1:7;
[ Acc_resp_ambient ] = Z_AmbientVibration( Nos_Dof, Ambient_Force_amp, Mass_global, Stiff_global, Damp_global, Time_Step,Duration );

CovMat  = NoiseCovariance( Acc_resp_ambient );


%%
 ModeNo=3;              %% mode to be identified
    
    omeg=Omega(ModeNo);
    zet=Zeta(ModeNo);

    
 [ etaddot, etaddot_w, etaddot_z] = getModalDerivatives( omeg, zet, time_final, force_final);
    
       
       %%
       phi_mode=Phi(:,ModeNo);
       
       Topt_fisher=zeros(Nos_Dof,1);
       NormTopt_fisher=zeros(Nos_Dof,1);
       
       [eigvec_mass, eigval_mass]=eig(Mass_Mat);
       sqrt_eigval_mass=sqrt(eigval_mass);       
       sqrt_mass=eigvec_mass*sqrt_eigval_mass*eigvec_mass';
       
%         sqrt_mass-sqrtm(Mass_Mat)
       
       
 for act_loc=1:7;
       
       dely_omeg_coeff=phi_mode.*phi_mode(act_loc,1);
       dely_zeta_coeff=phi_mode.*phi_mode(act_loc,1);
       
%        dely_phi_coeff=phi_mode(act_loc,1)*ones(Nos_Dof);

       dely_phi_coeff=phi_mode(act_loc,1)*eye(Nos_Dof);
%        dely_phi_coeff(:,act_loc)=phi_mode;
%        dely_phi_coeff(act_loc,act_loc)=2*dely_phi_coeff(act_loc,act_loc);
       
       dely_phi_coeff(:,act_loc)=dely_phi_coeff(:,act_loc)+phi_mode;
       
       dely_omeg_series=zeros(Nos_Dof,1,numel(force_final));
       dely_zeta_series=zeros(Nos_Dof,1,numel(force_final));
       dely_phi_series=zeros(Nos_Dof,Nos_Dof,numel(force_final));
              
for i=1:numel(force_final)
        dely_omeg_series(:,1,i)=dely_omeg_coeff.*etaddot_w(i);
        dely_zeta_series(:,1,i)=dely_zeta_coeff.*etaddot_z(i);
        dely_phi_series(:,:,i)=dely_phi_coeff.*etaddot(i);           
end

Ht_0=[dely_omeg_series, dely_zeta_series, dely_phi_series];

fisher1=zeros(size(Ht_0,2), size(Ht_0,2), numel(force_final));           %% as Ht_0 tranpose into Ht_0 is required.
for i=1:numel(force_final)
    fisher1(:,:,i)=Ht_0(:,:,i)'*CovMat*Ht_0(:,:,i);
end

fisher2=zeros(size(fisher1,1), size(fisher1,2));
for i=1:size(fisher1,1)
    for j=1:size(fisher1,2)
        fisher2(i,j)=Time_Step*trapz(fisher1(i,j,:));
    end
end

Topt_fisher(act_loc)=trace(fisher2);

% Trans=diag([1/omeg, 1/zet, ones(1,Nos_Dof)]);
% Trans=diag([1/omeg; 1/zet; diag(sqrtm(Mass_Mat))]);

Trans=zeros(size(fisher2));
Trans(1,1)=1/omeg;
Trans(2,2)=1/zet;
Trans(3:end,3:end)=sqrt_mass;

Norm_fisher2=inv(Trans)'*fisher2*inv(Trans);
NormTopt_fisher(act_loc)=trace(Norm_fisher2);

 end
 
 [Tval,Trank]=sort(Topt_fisher, 'descend')
 [normTval,normTrank]=sort(NormTopt_fisher, 'descend')












