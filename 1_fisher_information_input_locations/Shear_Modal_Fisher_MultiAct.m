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

% %%      impulse function
% forcevec=zeros(Nt,1);
% forcevec(1,1)=Force_Amp;

%% Gaussian Random White Noise
Act_Nos=2;

forcevec=Force_Amp*randn(Nt, Act_Nos);

%%

force(1,:)=0;
force(2:Nt+1,1)=Time_series;
force(2:Nt+1,2:Act_Nos+1)=forcevec;
% forcevec=forcevec';

time_final=force(:,1);
force_final=force(:,2:end);


figure(1)
for i=1:Act_Nos
    subplot(Act_Nos,1,i)
    plot(time_final, force_final(:,i));
end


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
Zeta=0.03*ones(1,Nos_Dof) ;      %damping ratios

%%
 ModeNo=1;              %% mode to be identified
    
    omeg=Omega(ModeNo);
    zet=Zeta(ModeNo);

etaddot=zeros(numel(time_final), Act_Nos);
etaddot_w=zeros(numel(time_final), Act_Nos);
etaddot_z=zeros(numel(time_final), Act_Nos);
    
for i=1:Act_Nos
 [ etaddot(:,i), etaddot_w(:,i), etaddot_z(:,i)] = getModalDerivatives( omeg, zet, time_final, force_final(:,i));
end
    
       
       %%
       phi_mode=Phi(:,ModeNo);
       
       Topt_fisher=zeros(Nos_Dof,1);
       NormTopt_fisher=zeros(Nos_Dof,1);
       
       [eigvec_mass, eigval_mass]=eig(Mass_Mat);
       sqrt_eigval_mass=sqrt(eigval_mass);       
       sqrt_mass=eigvec_mass*sqrt_eigval_mass*eigvec_mass';
       
%         sqrt_mass-sqrtm(Mass_Mat)


combs=nchoosek(1:Nos_Dof, Act_Nos);      % all the combinations

% z=1:size(combs,1)
%     Bl=zeros(n,2);
%  Bl(combs(z,1),1)=1.0;  % Input Force at the 3rd floor
%  Bl(combs(z,2),2)=1.0;    % Input Force at the 5th floor
       
       
for CombNo =1:size(combs,1)
    
    Ht_1=zeros(Nos_Dof, Nos_Dof+2, numel(time_final), Act_Nos);

for No_act=1:Act_Nos
    
    act_loc=combs(CombNo,No_act);
       
       dely_omeg_coeff=phi_mode.*phi_mode(act_loc,1);
       dely_zeta_coeff=phi_mode.*phi_mode(act_loc,1);
       
%        dely_phi_coeff=phi_mode(act_loc,1)*ones(Nos_Dof);

       dely_phi_coeff=phi_mode(act_loc,1)*eye(Nos_Dof);
%        dely_phi_coeff(:,act_loc)=phi_mode;
%        dely_phi_coeff(act_loc,act_loc)=2*dely_phi_coeff(act_loc,act_loc);
       
       dely_phi_coeff(:,act_loc)=dely_phi_coeff(:,act_loc)+phi_mode;
       
       dely_omeg_series=zeros(Nos_Dof,1,numel(time_final));
       dely_zeta_series=zeros(Nos_Dof,1,numel(time_final));
       dely_phi_series=zeros(Nos_Dof,Nos_Dof,numel(time_final));
              
for i=1:numel(time_final)
        dely_omeg_series(:,1,i)=dely_omeg_coeff.*etaddot_w(i, No_act);
        dely_zeta_series(:,1,i)=dely_zeta_coeff.*etaddot_z(i, No_act);
        dely_phi_series(:,:,i)=dely_phi_coeff.*etaddot(i, No_act);           
end

Ht_1(:,:,:,No_act)=[dely_omeg_series, dely_zeta_series, dely_phi_series];

end

Ht_0=sum(Ht_1,4);

fisher1=zeros(size(Ht_0,2), size(Ht_0,2), numel(time_final));           %% as Ht_0 tranpose into Ht_0 is required.
for i=1:numel(time_final)
    fisher1(:,:,i)=Ht_0(:,:,i)'*Ht_0(:,:,i);
end

fisher2=zeros(size(fisher1,1), size(fisher1,2));
for i=1:size(fisher1,1)
    for j=1:size(fisher1,2)
        fisher2(i,j)=Time_Step*trapz(fisher1(i,j,:));
    end
end

Topt_fisher(CombNo)=trace(fisher2);

% Trans=diag([1/omeg, 1/zet, ones(1,Nos_Dof)]);
% Trans=diag([1/omeg; 1/zet; diag(sqrtm(Mass_Mat))]);

Trans=zeros(size(fisher2));
Trans(1,1)=1/omeg;
Trans(2,2)=1/zet;
Trans(3:end,3:end)=sqrt_mass;

Norm_fisher2=inv(Trans)'*fisher2*inv(Trans);
NormTopt_fisher(CombNo)=trace(Norm_fisher2);

 end
 
 [Tval,Trank]=sort(Topt_fisher, 'descend')
 [normTval,normTrank]=sort(NormTopt_fisher, 'descend')












