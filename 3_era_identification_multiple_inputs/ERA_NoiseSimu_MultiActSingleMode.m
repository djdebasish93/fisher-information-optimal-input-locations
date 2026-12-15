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

Act_Nos=2;

% Load Excitation data
Time_step=0.01;           % dt=input('Time step  ');
Duration=100;         %Duration=input('Time duration  ');
Time_series=(Time_step:Time_step:Duration)';        %time series
Nt=length(Time_series);
load('MultAct_InputForce.mat','input_force')              % LOAD PRE-GENERATED INPUT FORCES --- ALSO USED IN FISHER

%input_force=randn(Nt,Act_Nos); input_force=input_force*Force_amp;  % TO GENERATE NEW INPUT FORCES
%save('MultAct_InputForce.mat','input_force')                       % SAVE NEW INPUT FORCES FOR USE IN FIM COMPUTATIONS AND FURTHER TRIALS

ExtraNoise=2+(20-2)*rand(Total_trial,1);

Reqd_Modes=1:3;

combs=nchoosek(1:Dof_Nos, Act_Nos);      % all the combinations4
Error_Mat1=zeros(3,numel(Reqd_Modes),Total_trial, size(combs,1));
Error_Mat2=zeros(3,numel(Reqd_Modes),Total_trial, size(combs,1));

nmark=200; % no. of markov parameters

warning('off');

for trial=1:Total_trial
    tic
       
for CombNo=1:size(combs,1);
    
    [trial, CombNo]
    
    Act_Loc=combs(CombNo,:);
    [DebaReqd1,DebaReqd2] = AllERAFuncShearMultiAct2(Dof_Nos,Mass,Stiff,...
        Damping_ratio,Act_Loc,ExtraNoise(trial),Reqd_Modes,input_force,Nt,Time_series,nmark); 
    
    Error_Mat1(:,:,trial,CombNo)=DebaReqd1;         % Absolute Error
    Error_Mat2(:,:,trial,CombNo)=DebaReqd2;         % Relative Error

   
end
toc
end

Error_Mat_Mean1=zeros(3,numel(Reqd_Modes),size(combs,1));
Error_Mat_Mean2=zeros(3,numel(Reqd_Modes),size(combs,1));
Error_Mat_Std1=zeros(3,numel(Reqd_Modes),size(combs,1));
Error_Mat_Std2=zeros(3,numel(Reqd_Modes),size(combs,1));

count=zeros(numel(Reqd_Modes),size(combs,1)); gg=cell(numel(Reqd_Modes),size(combs,1));
for i=1:numel(Reqd_Modes); 
    for j=1:size(combs,1); 
        for k=1:Total_trial;
            if((Error_Mat1(3,i,k,j)>0.99)||(abs(Error_Mat2(1,i,k,j))>10)); 
                count(i,j)=count(i,j)+1; 
                gg{i,j}=[gg{i,j} k];
            end
        end
    end
end
max(max(count))             % DISPLAY NO. OF INSTANCES WHEN MODECOULD NOT BE IDENTIFIED

for i=1:numel(Reqd_Modes); 
    for j=1:size(combs,1); 
       hh=setdiff(1:Total_trial,gg{i,j});
       Error_Mat_Mean1(:,i,j)=mean(Error_Mat1(:,i,hh,j),3);
       Error_Mat_Mean2(:,i,j)=mean(Error_Mat2(:,i,hh,j),3);
       Error_Mat_Std1(:,i,j)=std(Error_Mat1(:,i,hh,j),0,3);
       Error_Mat_Std2(:,i,j)=std(Error_Mat2(:,i,hh,j),0,3);
    end
end

err_var_freq_ms_damp_1=zeros(size(combs,1),numel(Reqd_Modes)); 
err_var_freq_ms_damp_2=zeros(size(combs,1),numel(Reqd_Modes));
err_std_freq_ms_damp_1=zeros(size(combs,1),numel(Reqd_Modes)); 
err_std_freq_ms_damp_2=zeros(size(combs,1),numel(Reqd_Modes));

for i=1:size(combs,1); 
    for j=1:numel(Reqd_Modes);
        err_var_freq_ms_damp_1(i,j)=sum(Error_Mat_Std1(:,j,i).^2);
        err_var_freq_ms_damp_2(i,j)=sum(Error_Mat_Std2(:,j,i).^2);
        err_std_freq_ms_damp_1(i,j)=sum(Error_Mat_Std1(:,j,i));
        err_std_freq_ms_damp_2(i,j)=sum(Error_Mat_Std2(:,j,i));
    end
end

aa=zeros(size(combs,1),numel(Reqd_Modes)); bb=zeros(size(combs,1),numel(Reqd_Modes));
cc=zeros(size(combs,1),numel(Reqd_Modes)); dd=zeros(size(combs,1),numel(Reqd_Modes));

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


load num_5DOF.mat                           % LOAD DIFFERENT COMBINATIONS SORTED RANKWISE AS PER FISHER
aa1=zeros(size(aa));bb1=zeros(size(bb));cc1=zeros(size(cc));dd1=zeros(size(dd));
for j=1:numel(Reqd_Modes);                  % SORT ERROR VARIANCES/STDs AS PER FISHER'S RANKING OF COMBINATIONS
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