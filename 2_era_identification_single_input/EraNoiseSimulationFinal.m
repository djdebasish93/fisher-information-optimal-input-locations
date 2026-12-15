% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all

Dof_Nos=5;           %no of dof

Mass=2500*ones(1,Dof_Nos); 
Stiff=10^6*5*ones(1,Dof_Nos);
Damping_ratio=0.05;

Total_trial=500;

Time_step=0.01;           % dt=input('Time step  ');
Duration=100;         %Duration=input('Time duration  ');
Force_amp=1000;

ExtraNoise=2+(20-2)*rand(Total_trial,1);

Reqd_Modes=1:3;

Error_Mat1=zeros(3,numel(Reqd_Modes),Total_trial, Dof_Nos);
Error_Mat2=zeros(3,numel(Reqd_Modes),Total_trial, Dof_Nos);


for trial=1:Total_trial;
    tic
    trial
    
    for ForceDof=1:Dof_Nos;
        
        [DebaReqd,Omega_Hz,Damping_ratio] = AllFuncShear6(Dof_Nos,...
            Mass,Stiff,Damping_ratio,ForceDof,ExtraNoise(trial),Reqd_Modes,...
            Time_step,Duration,Force_amp);
        
        Error_Mat1(:,:,trial,ForceDof )=DebaReqd(5:7,:);    % Absolute Error
        Error_Mat2(:,:,trial,ForceDof )=DebaReqd(8:10,:);   % Relative Error
           
    end
    toc
end

%% error computation only 

Error_Mat_Mean1=zeros(3,numel(Reqd_Modes),Dof_Nos);
Error_Mat_Mean2=zeros(3,numel(Reqd_Modes),Dof_Nos);
Error_Mat_Std1=zeros(3,numel(Reqd_Modes),Dof_Nos);
Error_Mat_Std2=zeros(3,numel(Reqd_Modes),Dof_Nos);

count=zeros(numel(Reqd_Modes),Dof_Nos); gg=cell(numel(Reqd_Modes),Dof_Nos);
for i=1:numel(Reqd_Modes); 
    for j=1:Dof_Nos; 
        for k=1:Total_trial;
            if((Error_Mat1(3,i,k,j)>0.99)||(abs(Error_Mat2(1,i,k,j))>5)); 
                count(i,j)=count(i,j)+1; 
                gg{i,j}=[gg{i,j} k];
            end
        end
    end
end
max(max(count))             % DISPLAY NO. OF INSTANCES WHEN MODECOULD NOT BE IDENTIFIED

for i=1:numel(Reqd_Modes); 
    for j=1:Dof_Nos; 
       hh=setdiff(1:Total_trial,gg{i,j});
       Error_Mat_Mean1(:,i,j)=mean(Error_Mat1(:,i,hh,j),3);
       Error_Mat_Mean2(:,i,j)=mean(Error_Mat2(:,i,hh,j),3);
       Error_Mat_Std1(:,i,j)=std(Error_Mat1(:,i,hh,j),0,3);
       Error_Mat_Std2(:,i,j)=std(Error_Mat2(:,i,hh,j),0,3);
    end
end

err_var_freq_ms_damp_1=zeros(Dof_Nos,numel(Reqd_Modes)); 
err_var_freq_ms_damp_2=zeros(Dof_Nos,numel(Reqd_Modes));
err_std_freq_ms_damp_1=zeros(Dof_Nos,numel(Reqd_Modes)); 
err_std_freq_ms_damp_2=zeros(Dof_Nos,numel(Reqd_Modes));

for i=1:Dof_Nos; 
    for j=1:numel(Reqd_Modes);
        err_var_freq_ms_damp_1(i,j)=sum(Error_Mat_Std1(:,j,i).^2);
        err_var_freq_ms_damp_2(i,j)=sum(Error_Mat_Std2(:,j,i).^2);
        err_std_freq_ms_damp_1(i,j)=sum(Error_Mat_Std1(:,j,i));
        err_std_freq_ms_damp_2(i,j)=sum(Error_Mat_Std2(:,j,i));
    end
end

aa=zeros(Dof_Nos,numel(Reqd_Modes)); bb=zeros(Dof_Nos,numel(Reqd_Modes));
cc=zeros(Dof_Nos,numel(Reqd_Modes)); dd=zeros(Dof_Nos,numel(Reqd_Modes));

for j=1:numel(Reqd_Modes);
    aa(:,j)=err_var_freq_ms_damp_1(:,j)/max(err_var_freq_ms_damp_1(:,j));
    bb(:,j)=err_var_freq_ms_damp_2(:,j)/max(err_var_freq_ms_damp_2(:,j));
    cc(:,j)=err_std_freq_ms_damp_1(:,j)/max(err_std_freq_ms_damp_1(:,j));
    dd(:,j)=err_std_freq_ms_damp_2(:,j)/max(err_std_freq_ms_damp_2(:,j));
end

% display('Absolute error variance: Freq, MS and Damp'), aa
% display('Relative error variance: Freq, MS and Damp'), bb
% display('Absolute error std: Freq, MS and Damp'), cc
% display('Relative error std: Freq, MS and Damp'), dd

load num_5DOF.mat                           % LOAD DIFFERENT DOFS SORTED RANKWISE AS PER FISHER
aa1=zeros(size(aa));bb1=zeros(size(bb));cc1=zeros(size(cc));dd1=zeros(size(dd));
for j=1:numel(Reqd_Modes);                  % SORT ERROR VARIANCES/STDs AS PER FISHER'S RANKING OF DOFS
    aa1(:,j)=aa(num(:,j),j);    bb1(:,j)=bb(num(:,j),j);
    cc1(:,j)=cc(num(:,j),j);    dd1(:,j)=dd(num(:,j),j);
end

figure
for j=1:numel(Reqd_Modes);
    subplot(2,2,j)
    plot(aa1(:,j),'b'), hold on, plot(bb1(:,j),'b--'), hold on
    plot(cc1(:,j),'r'), hold on, plot(dd1(:,j),'r--'), hold on
end
 

%save('ERA_results_Aug2018.mat')            % SAVE NEW RESULTS --- ALL WORKSPACE VARIABLES

