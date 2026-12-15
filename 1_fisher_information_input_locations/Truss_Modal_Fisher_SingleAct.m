% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Truss Model
Member_nos=19;                   %no of members
Dof_nos=18;                   % no of dof (9 movable joint)

Member_area=36e-6*ones(1,Member_nos);
Young_modulus=2e11;                % young modulus in N/m2
Rho=7850;               % density of steel in kg/m3

Length_panel=0.6;
Height_truss=0.2;
Hypoteneus=sqrt((0.5*Length_panel)^2+Height_truss^2);
Angle_member=atan(Height_truss*2/Length_panel);

Member_mat=[ Length_panel       0       1       2       3       4;
        Length_panel       0       3        4      5         6;
        Length_panel       0       5       6       7           8;
        Length_panel       0       7       8       9           10;
        
        Length_panel       0       0       0       11          12;
        Length_panel       0       11      12      13      14;
        Length_panel       0       13      14      15      16;
        Length_panel       0       15      16      17      18;
        Length_panel       0       17      18      0      0;
        
        Hypoteneus      pi-Angle_member       1       2       0       0;
        Hypoteneus           Angle_member        1       2       11      12;
         Hypoteneus      pi-Angle_member       3       4       11       12;
        Hypoteneus           Angle_member        3       4       13      14;    
         Hypoteneus      pi-Angle_member       5       6       13       14;
        Hypoteneus           Angle_member        5       6       15      16;
        Hypoteneus      pi-Angle_member       7       8       15       16;
        Hypoteneus           Angle_member        7       8       17      18;
        Hypoteneus      pi-Angle_member       9       10       17       18;
        Hypoteneus           Angle_member        9       10       0      0;];

      

Stiff_global=zeros(Dof_nos,Dof_nos);               % stiffness matrix
Mass_global=zeros(Dof_nos,Dof_nos);
  for i=1:Member_nos
      
    Member_row=Member_mat(i,:);
    Member_length=Member_mat(:,1);
    Member_angle=Member_mat(:,2);
    Transform=[cos(Member_angle(i)) sin(Member_angle(i)) 0 0;
        -sin(Member_angle(i)) cos(Member_angle(i)) 0 0;
        0 0 cos(Member_angle(i)) sin(Member_angle(i));
        0 0  -sin(Member_angle(i)) cos(Member_angle(i))];
    
    Member_stiffness(i)=Young_modulus*Member_area(i)/Member_length(i);
    Local_stiffness=Young_modulus*Member_area(i)/Member_length(i)*[ 1 0 -1 0;
                 0 0  0 0;
                 -1 0 1 0;
                 0  0 0 0];
  Trans_stiff=Transform'*Local_stiffness*Transform;
  
  %     M1=RO*Ar(i)*l(i)/2*[      1,   0,  0 ,  0;...
%                           0,   1,   0,  0;...
%                           0,   0,   1,  0;...
%                           0,   0,   0,  1];

    Local_mass=Rho*Member_area(i)*Member_length(i)/6*[      2,   0,  1 ,  0;...
                                                        0,   2,   0,  1;...
                                                        1,   0,   2,  0;...
                                                        0,   1,   0,  2];
                                                    
   Trans_mass=Transform'*Local_mass*Transform;                                                 
                                               
          for j=1:4          
            for k=1:4
               if Member_row(2+j)~=0 
                 if Member_row(2+k)~=0
                    ii=Member_row(2+j);
                    jj=Member_row(2+k);
                    Stiff_global(ii,jj)=Stiff_global(ii,jj)+Trans_stiff(j,k);
                  Mass_global(ii,jj)=Mass_global(ii,jj)+Trans_mass(j,k);
                end
                  end
              end
          end  
       end
          


Additional_mass0=[3.189+2.92, 3.002+3.1, 3.076+3.028, 3.07+2.986];          %% wt of disks
Additional_mass=Additional_mass0+(0.519+0.289)*ones(1,4);       %% weight of pans
Additional_mass_dof=[12, 14, 16, 18];
Mass_dof=zeros(1,Dof_nos);
for i=1:numel(Additional_mass_dof)
    Mass_dof(Additional_mass_dof(i))=Additional_mass(i);
end
Additional_massmat=Mass_dof+0.2*ones(1,Dof_nos);       %% extra 200 grams for small gusset plates, screws and accelerometers
                                            
Mass_global=Mass_global+diag(Additional_massmat);



[Exactphi,Lambda]=eig(Stiff_global,Mass_global);
lambda=diag(Lambda);
freq=sqrt(lambda)/2/pi;

[freq,indx]=sort(freq,'ascend');
Exactphi1=zeros(size(Exactphi));

for i=1:length(freq); 
    Exactphi1(:,i)=Exactphi(:,indx(i)); 
end
Exactphi=Exactphi1;

Omega_rad=sort(sqrt(eig(Stiff_global,Mass_global)));        %rayleigh damping
Omega_Hz=Omega_rad/2/pi

    
    %% Fisher Information Matrix (Modal Parameter Identification)
    
  %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Excitation data
Force_amp=100;          %S=input('Force intensity of white noise   ');
Time_Step=0.0005;           % dt=input('Time step  ');
Duration=4;         %Duration=input('Time duration  ');

Time_series=(Time_Step:Time_Step:Duration)';        %time series
Nt=length(Time_series);

% rayleigh damping
Zeta=0.03*ones(1,Dof_nos);      %damping ratios
Omega=Omega_rad;

%%      impulse function
Force_vec=zeros(Nt,1);
Force_vec(1,1)=Force_amp;

force(1,:)=0;
force(2:Nt+1,1)=Time_series;
force(2:Nt+1,2)=Force_vec;


time_final=force(:,1);
force_final=force(:,2);


%%
 ModeNo=1;              %% mode to be identified
    
    omeg=Omega(ModeNo);
    zet=Zeta(ModeNo);
   
     [ etaddot, etaddot_w, etaddot_z] = getModalDerivatives( omeg, zet, time_final, force_final);

  %%
       phi_mode=Exactphi(:,ModeNo);
      
       
       Topt_fisher=zeros(Dof_nos,1);
       NormTopt_fisher=zeros(Dof_nos,1);
       
       [eigvec_mass, eigval_mass]=eig(Mass_global);
       sqrt_eigval_mass=sqrt(eigval_mass);       
       sqrt_mass=eigvec_mass*sqrt_eigval_mass*eigvec_mass';
       
       %         sqrt_mass-sqrtm(Mass_global)
       
 for act_loc=2:2:18;
       
       dely_omeg_coeff=phi_mode.*phi_mode(act_loc,1);
       dely_zeta_coeff=phi_mode.*phi_mode(act_loc,1);
       
%        dely_phi_coeff=phi_mode(act_loc,1)*ones(Nos_Dof);
       dely_phi_coeff=phi_mode(act_loc,1)*eye(Dof_nos);
       
%        dely_phi_coeff(:,act_loc)=phi_mode;
%        dely_phi_coeff(act_loc,act_loc)=2*dely_phi_coeff(act_loc,act_loc);
       
       dely_phi_coeff(:,act_loc)=dely_phi_coeff(:,act_loc)+phi_mode;
       
       dely_omeg_series=zeros(Dof_nos,1,numel(force_final));
       dely_zeta_series=zeros(Dof_nos,1,numel(force_final));
       dely_phi_series=zeros(Dof_nos,Dof_nos,numel(force_final));
              
for i=1:numel(force_final)
        dely_omeg_series(:,1,i)=dely_omeg_coeff.*etaddot_w(i);
        dely_zeta_series(:,1,i)=dely_zeta_coeff.*etaddot_z(i);
        dely_phi_series(:,:,i)=dely_phi_coeff.*etaddot(i);           
end

Ht_0=[dely_omeg_series, dely_zeta_series, dely_phi_series];

fisher1=zeros(size(Ht_0,2), size(Ht_0,2), numel(force_final));           %% as Ht_0 tranpose into Ht_0 is required.
for i=1:numel(force_final)
    fisher1(:,:,i)=Ht_0(:,:,i)'*Ht_0(:,:,i);
end

fisher2=zeros(size(fisher1,1), size(fisher1,2));
for i=1:size(fisher1,1)
    for j=1:size(fisher1,2)
        fisher2(i,j)=Time_Step*trapz(fisher1(i,j,:));
    end
end

Topt_fisher(act_loc)=trace(fisher2);

% Trans=diag([1/omeg, 1/zet, ones(1,Nos_Dof)]);
% Trans=diag([1/omeg; 1/zet; diag(sqrtm(Mass_global))]);

Trans=zeros(size(fisher2));
Trans(1,1)=1/omeg;
Trans(2,2)=1/zet;
Trans(3:end,3:end)=sqrt_mass;




Norm_fisher2=inv(Trans)'*fisher2*inv(Trans);
NormTopt_fisher(act_loc)=trace(Norm_fisher2);

 end
 
  [Tval,Trank]=sort(Topt_fisher, 'descend')
   [normTval,normTrank]=sort(NormTopt_fisher, 'descend')
