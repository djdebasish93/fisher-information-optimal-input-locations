% -------------------------------------------------------------------------
% Part of the code for: D. Jana, S. Mukhopadhyay, S. Ray-Chaudhuri (2019).
% "Fisher information-based optimal input locations for modal identification"
% Journal of Sound and Vibration. https://doi.org/10.1016/j.jsv.2019.06.040
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [freq_est, damp_est, MS_est] = IdentifyMarkov(f,y,dt,nmark)


%% Identify Markov Parameters
% Each markov parameter is a matrix of size nout x ninp
% nmark = no. of markov parameters 
% ninp =no. of inputs (forces)
% nout = no. of outputs (responses)
% nt = no. of data points in input/output histories (time instants when data is recorded)
% dt = sampling time
% f = input force matrix (nt x ninp)
% y = output response matrix (nt x nout)
% mark_para = matrix of markov parameters (nout x ninp*nmark)
% mark_para_reshaped = 3D array of markov parameters (nout x ninp x nmark)


nt=size(f,1);
ninp=size(f,2);
nout=size(y,2);

Y=y';
U=zeros(ninp*nmark,nt);
for j=1:nt;
    for i=1:nmark;
        if(i<=j); U((i-1)*ninp+1:i*ninp,j)=f(j-i+1,:)'; end
    end
end
mark_para =Y/U; 
mark_para_reshaped = zeros(nout,ninp,nmark);
for k = 1:nmark;
    mark_para_reshaped(:,:,k)=mark_para(:,(k-1)*ninp+1:k*ninp);
end

% figure
% t =0:dt:(nmark-1)*dt;
% l=0;
% for i = 1:nout;
%     for j = 1:ninp;
%         l = l + 1;
%         subplot(nout,ninp,l)
%         plot(t,squeeze(mark_para_reshaped(i,j,:)),'linewidth',2)
% %         check from the plots that the elements of the markov parameters 
% %         are settling down with time (like the pulse response). 
% %         If not, re-run with a larger value of nmark.
%     end
% end


%% Identify state space model with ERA
Dd_est=mark_para_reshaped(:,:,1);
nrows_hankel=100; ncol_hankel=80;            % These are the block rows of 
                                            % the hankel matrix – Change if 
                                            % necessary – based on separation 
                                            % of structural and noise modes 
                                            % visually seen in singular value plot 
H1=zeros(nout*nrows_hankel,ninp*ncol_hankel);
for i=1:nrows_hankel; 
    for j=1:ncol_hankel;
        H1(nout*(i-1)+1:nout*i,ninp*(j-1)+1:ninp*j)=...
            mark_para_reshaped(:,:,j+i-1);
    end
end
[U,S,V] = svd(H1);

% figure, plot(diag(S),'*'), ylabel('Singular value magnitude'), xlabel('Number')
% norder=input('Enter model order:')

norder=2*nout; % should be 2*Dof_nos but as this deals with full set of outputs hence Dof_nos=nout

U=U(:,1:norder); V=V(:,1:norder); S=S(1:norder,1:norder);
Obs_mat=U*S^(0.5); Cont_mat=S^(0.5)*V';
Cd_est=Obs_mat(1:nout,:); Bd_est=Cont_mat(:,1:ninp);
H2=zeros(nout*nrows_hankel,ninp*ncol_hankel);
for i=1:nrows_hankel; 
    for j=1:ncol_hankel;
        H2(nout*(i-1)+1:nout*i,ninp*(j-1)+1:ninp*j)=...
            mark_para_reshaped(:,:,j+i);
    end
end
Ad_est=Obs_mat\H2/Cont_mat;

%% Identify complex modal parameters
[VV,disc_poles]=eig(Ad_est);
disc_poles_abs=abs(diag(disc_poles)); disc_poles_ang=angle(diag(disc_poles));
cont_poles=log(disc_poles_abs)/dt+sqrt(-1)*disc_poles_ang/dt;
MS_comp_est=Cd_est*VV;

%% Identify real modal parameters
omg_est=zeros(1,norder/2); damp_est=zeros(1,norder/2);
MS_est=zeros(nout,norder/2);
for j=1:norder/2;
    omg_est(j)=abs(cont_poles(2*j-1));
    damp_est(j)=-real(cont_poles(2*j-1))./omg_est(j);
    num=real(MS_comp_est(:,2*j-1))'*imag(MS_comp_est(:,2*j-1));
    den=real(MS_comp_est(:,2*j-1))'*real(MS_comp_est(:,2*j-1));
    th=atan(-num/den); c=cos(th)+sqrt(-1)*sin(th);
    MS_est(:,j)=real(c*MS_comp_est(:,2*j-1));
end
[omg_est,indx] = sort(omg_est,'ascend');         freq_est=omg_est/2/pi;
damp_est1=damp_est; MS_est1=MS_est;
for j=1:norder/2;
    damp_est(1,j)=damp_est1(1,indx(j));    MS_est(:,j)=MS_est1(:,indx(j));
end













end

