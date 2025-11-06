clearvars -except Bp1 Bp2 Bp3 Bp4
%定义接收屏的大小范围
%[x,y]=meshgrid(0.1.*m);
load("D:\Program Files\Polyspace\R2020b\bin\sunspot\Is.mat")
Bp1=Date1;
Bp2=Date2;
Bp3=Date3;
Bp4=Date4;
% S1=load("Vs1.mat");
% S2=load("Vs2.mat");
% S3=load("Vs3.mat");
% S4=load("Vs4.mat");
% B1=struct2cell(S1);
% B2=struct2cell(S2);
% B3=struct2cell(S3);
% B4=struct2cell(S4);
% Bp1=B1{1,1};
% Bp2=B2{1,1};
% Bp4=B3{1,1};
% Bp5=B4{1,1};

x=0;
y=0;
%定义光源的属性
Rstar=0.15*6.963e8;%恒星的半径单位m
rmin=1;%宜居带内边界的位置1AU
rmax=1;%宜居带外边界的位置2AU
dist_us=10*206264*149597870*1000;%10pc附近的恒星，单位化为m


%microns

Distance=10*206264*149597870*1000; %units m;
D_star_planet=0.0403*149597870*1000;
%定义望远镜n组的参数，基线长度B和方向参数theta
Q=1;%x,y和天球坐标的对应，pixel_scale
L=262;%L.sintheta L>15需要分辨离恒星1AU的行星


NK=4;qe=0.01;
Tb=0.59;%望远镜的 a scale factor.
s=1;%基线长度之比
NB=262;
k_L=1.789;
%NB=Tb*lambda/((rmin+rmax)/2/dist_us);%基线长度的设置
LB=s.*NB;
rk=200;%定义望远镜半径,单位厘米四个望远镜口径一样，rk=A(面积单位cm2）*dt（s）*dlambda*通光效率
x1=NB/2;y1=LB/2;
x2=-NB/2;y2=LB/2;
x3=-NB/2;y3=-LB/2;
x4=NB/2;y4=-LB/2;
Dposition_telescope=0;


%光强和波长参数
% nlambda=7;
% lambda=nlambda*10.^-6;%microns
maxlam=12*10.^-6;
minlam=7*10.^-6;
tt=5000;%sec
ndlam=10;%宽波段取值
Nhalf=200;
Npsf=60;
per=2;%7等星7~12um流量大概为2 photon/s/m2/A
a1=textread('D:\pythonProject\flux2992.txt'); 
a2=textread('D:\pythonProject\wave2992.txt');
flux0=a1*NK*4*pi*rk.^2;
wave=a2;%A

h=6.626*10.^-34;%J.s
erg=1e-7;%erg与J的转化
c=3e8;%光速 m/s
flux=flux0*erg.*a2*1e-10/(h*c);
dlam=(maxlam-minlam)*1e10;
flux_dwave=round((78571-70152)/6);%0.5um的间距分隔波长；

sumflux=zeros(1,6);
for k=1:6
sumflux(k)=sum(flux(70152+(k-1)*flux_dwave:70152+(k)*flux_dwave),1)*dlam/(78571-70152);
end

plam=sumflux*tt*qe*0.15^2;
%plambda=plam(maxlam,minlam,NK,tt,rk,qe,per);%流量的计算问题；
%plambda=NK*50*tt*(rk.^2)*pi/4*5000*qe;
%plambda=2.5*2.5*1*NK*50*tt*(rk.^2)*pi/4*5000*qe; %photon/s/m2/nm





%导入行星流量 10pc处的地球样本
M=csvread('D:\pythonProject\Earth_288K_modtran_1002.csv',0,0);
Flux_planet=M(:,10);%(12um_32:70;11um:70:116;10um:116:171;9um:171:241;8um:241:330)unit:erg/(s.cm.^-2.um）
k=[1 32 70 116 171 241 330];
lambda=(7:12);
I0_planet=zeros(1,6);
for k_fplanet=1:6
    n_lambda=lambda(7-k_fplanet);
    n_Flux=Flux_planet(k(7-k_fplanet):k(8-k_fplanet));
    I0_planet(k_fplanet)=(sum(n_Flux)/length(n_Flux))*4*pi*rk.^2*tt*qe*(n_lambda*1e-6)/(6.626e-27*3e8);%unit:photons
end


ksize=0;
Lambda_range=7:12;



%恒星参数
dNh=0.005;%分辨率
Nh=1.5;
kNh=2*(Nh/dNh)+1;
Vs1=zeros(kNh);
Vs2=zeros(kNh);
Vs3=zeros(kNh);
Vs4=zeros(kNh);
pixelscal=Rstar/(Distance*Nh);

%黑子参数
dposition=0.02;
initial_position=(-1.5:dposition:1.5);
sizeofspot=input('请恒星活动区域半径（R_earth）：');%1单位大小的黑子和恒星的面积之比为 0.1*0.1/4*Nh*Nh
Tsunspot=1/2;
vspotx=0.01;%x方向的速度为：1/2000恒星半径/s
vspoty=0.01;%x方向的速度为：1/2000恒星半径/s
spot_time=100;
ks=1;%黑子光强变化系数
%黑子随着太阳自转的变化
wt=14.713/(24*60*60);%太阳赤道自转角速度 单位：度/秒
thetai=0;
%U矩阵
U=1/4*transpose([0,0,sqrt(2),sqrt(2);sqrt(2),sqrt(2),0,0; 1 -1 1i -1i;1i -1i 1 -1]);
%作图
n=Nhalf;
RR=n-1;
nn=(n*2+1).^2;
k=[-n:n];
xplot=4.*k/n;
yplot=4.*k/n;

%行星参数
% Isp=1e-3;%行星恒星光强比的1/2次方
pixel_planet=D_star_planet/Distance;

Temp=input('请输入温度（K）：');%(500:500:5500);

num_datesize=length(initial_position);


sizes=zeros(num_datesize,num_datesize);
snoise=zeros(num_datesize,num_datesize);
snrs=zeros(num_datesize,num_datesize);
space=zeros(num_datesize,num_datesize);Iplanet_list=zeros(num_datesize,num_datesize);
Istar_list=zeros(num_datesize,num_datesize);
Noise_list=zeros(num_datesize,num_datesize);
Istar4_list=zeros(num_datesize,num_datesize);
kposition=zeros(num_datesize,num_datesize);



Tem=Temp;
kT=(EspotperEsun(2992,Tem,7,12));

for positionx=initial_position
for    positiony=initial_position
    
size_spot=sizeofspot;
    
bsize=(size_spot)/10; 
% Vs1=Vs10;Vs2=Vs20;Vs3=Vs30;Vs4=Vs40;
    

ksize=ksize+1;
num=0;

% pixelscal=lambda/(NB*Nhalf);
numberof=2.*Nhalf+1;
nn=(numberof).^2;
Istar=zeros(1,nn);
alphasn=zeros(1,100);
betasn=zeros(1,100);
%alpha1和beta1表示行星距离恒星的角距单位为角秒，alpha、beta是行星初始位置
kk=0;
ksnr=0;
zsn1=zeros(1,11);

Vp1=zeros(1,nn);Vp2=zeros(1,nn);Vp3=zeros(1,nn);Vp4=zeros(1,nn);
numdt=1;

Isave = zeros(1,nn );
Isave1=zeros(1,nn );
Isave2=zeros(1,nn );
Vsave=zeros(1, nn);
Istar1=zeros(1, nn);
Istar2=zeros(1, nn);
Istar3=zeros(1,nn);
Istar4=zeros(1,nn);
Iplanet=zeros(1,nn);
snrk=zeros(1,nn);
alphasn60=zeros(1,100);
betasn60=zeros(1,100);
alphasn180=zeros(1,100);
betasn180=zeros(1,100);

for nlambda=Lambda_range
    plambda=plam(nlambda-6);
      I_planet=I0_planet(nlambda-6);
      
    Is1=Bp1{1,nlambda-6};
    Is2=Bp2{1,nlambda-6};
    Is3=Bp3{1,nlambda-6};
    Is4=Bp4{1,nlambda-6};
   
    
   lambda=nlambda*10.^-6;


for ndt=spot_time
    dt=ndt*10;
for kdet=Dposition_telescope
    
detopd=kdet/1000*lambda;
dk=detopd/lambda*NB*1/2;
dd=-dk+(dk+dk)*rand(8,1);

dx1=dk;dy1=0;
dx2=0;dy2=0;
dx3=0;dy3=0;
dx4=0;dy4=0;

x11=x1+dx1;
x22=x2+dx2;
x33=x3+dx3;
x44=x4+dx4;

y11=y1+dy1;
y22=y2+dy2;
y33=y3+dy3;
y44=y4+dy4;

%改成圆形
% for detlambda=1:ndlam
%     lambda=7*10.^-6+0.5*10.^-6*detlambda;
klam=1/lambda;%宽波段波长的叠加sum（1/lambda）


%     kkk=detlambda;
    Is=1;
%     Ip=Is*Isp; 
%    
%     ksp=200;
% Istar12=zeros(1,ksp);
% Istar34=zeros(1,ksp);
% %此处计算恒星产生的泊松误差
% for number=1:ksp
   
%     Istar1=0;Istar2=0;Istar3=0;Istar4=0;
%     ws1=0;ws2=0;ws3=0;ws4=0;
    blackx0=positionx;
    
    blacky0=positiony;
    thetax0=asind(blackx0/Nh);
    thetay0=asind(blacky0/Nh);
    %thetai=theta0+wt*dt;
    if thetai-90>1e-2
        thetai=90;
    end
   
%自转轴垂直于水平面
    blackx=blackx0;%ceil((10*sind(theta0+wt*dt))*10)/10;%+vspotx*dt;
    blacky=blacky0;
%自转轴平行于水平面
%     blackx=9;%+vspotx*dt;
%     blacky=ceil((10*sind(theta0+wt*dt))*10)/10;%+vspotx*dt;
    
%黑子投影面积大小随着时间变化  1小时之后变为原本的10倍
%黑子投影面积大小随着时间变化 cosi*S,转到背面考虑
% if dt>=36
%    ks=0.3;
% else
% end


nullnum=0;
%
A=(blackx-bsize*cosd(thetax0)*cosd(thetay0):dNh:blackx+bsize*cosd(thetax0)*cosd(thetay0));
B=(blacky-bsize*cosd(thetax0)*cosd(thetay0):dNh:blacky+bsize*cosd(thetax0)*cosd(thetay0));
for alphass=A
for betass=B
    
 if (alphass^2+betass^2)<=2.25
  num=num+1;
  alphas=pixelscal*alphass;
  betas=pixelscal*betass;
% Is1=random('Poisson',sqrt(plambda)/(2*Nh+1).^2);
%  if abs(alphass-blackx)<=bsize*cosd(thetai)&&abs(betass-blacky)<=bsize
   Nx=round((alphass/dNh)+Nh/dNh+1);
   Ny=round((betass/dNh)+Nh/dNh+1);
  Isun=1/(kNh);
  %[phis1,phis2,phis3,phis4]=phiss4(alphas,betas,x11,y11,x22,y22,x33,y33,x44,y44,klam);
  Is0=Isun;%random('Poisson',Isun*1e5)/1e5; 
%   if nullnum<=120
  Is0=ks*Is0*kT;%可以先算单波长，和波长有关系，不能整体五等份；+(1-sizeofspot)*(1-EspotperEsun(5785,3000,7,12)));%黑体辐射能量比，太阳黑子温度3000K文献支持，耀斑9000k,太阳温度5780k,7-12um波段积分。
%    nullnum=nullnum+1;
%    else 
%    Is0=0;
     Is1(Nx,Ny)=Is0/Isun*Is1(Nx,Ny);
     Is2(Nx,Ny)=Is0/Isun*Is2(Nx,Ny);
     Is3(Nx,Ny)=Is0/Isun*Is3(Nx,Ny);
     Is4(Nx,Ny)=Is0/Isun*Is4(Nx,Ny);
%     Vs1(Nx,Ny)=Is0.*1/2*(cos(phis1)+1i.*sin(phis1));
%     Vs2(Nx,Ny)=Is0.*1/2*(cos(phis2)+1i.*sin(phis2));
%     Vs3(Nx,Ny)=Is0.*1/2*(cos(phis3)+1i.*sin(phis3));
%     Vs4(Nx,Ny)=Is0.*1/2*(cos(phis4)+1i.*sin(phis4));
%     %
%     [V,W,Is1(Nx,Ny),Is2(Nx,Ny),Is3(Nx,Ny),Is4(Nx,Ny)]=combiner(Vs1(Nx,Ny),Vs2(Nx,Ny),Vs3(Nx,Ny),Vs4(Nx,Ny),U);
 end
 


end
end
%%a=1;
end
end
I11=sum(sum(Is1));
I22=sum(sum(Is2));
I33=sum(sum(Is3));
I44=sum(sum(Is4));
% I33-I44

% V1=Vs1;
% V2=Vs2;
% V3=Vs3;
% V4=Vs4;
% U=1/2*transpose([0,0,sqrt(2),sqrt(2);sqrt(2),sqrt(2),0,0; 1 -1 1i -1i;1i -1i 1 -1]);
% [V,W,Istar1,Istar2,Istar3,Istar4]=combiner(V1,V2,V3,V4,U);
% Istar1=1/4*(norm(ws1/(2*Nh+1).^2)).^2;
% Istar2=1/4*(norm(ws2/(2*Nh+1).^2)).^2;
% Istar3=1/4*(norm(ws3/(2*Nh+1).^2)).^2;
% Istar4=1/4*(norm(ws4/(2*Nh+1).^2)).^2;
% Istar12(1,number)=(Istar1-Istar2);
% Istar34(1,number)=(Istar3-Istar4);
% end
% Istarpo12=rms(Istar12)-abs(mean(Istar12));
% Istarpo34=rms(Istar34)-abs(mean(Istar34));

% U=transpose([0,0,1/sqrt(2),1/sqrt(2);   1/sqrt(2),1/sqrt(2),0,0;   1/2 1/2 1/2 1/2;-1/6, 14^(1/2)/6 - 1/2, -5/6, - 14^(1/2)/6 - 1/2]);



number=0;
kk1=0;
for alphaL=0.509420514*1.789
   for betaL=0.22998436*1.789
        number=1+number;
        alphap=alphaL*pixel_planet;
        betap=betaL*pixel_planet;
         [phi1,phi2,phi3,phi4]=phiss4(alphap,betap,x11,y11,x22,y22,x33,y33,x44,y44,klam);
%         phi1=(2.*pi.*(pixelscal*alpha1.*(x1+dx1)+pixelscal*beta1.*(y1+dy1))*klam);
%         phi2=(2.*pi.*(pixelscal*alpha1.*(x2+dx2)+pixelscal*beta1.*(y2+dy2))*klam);
%         phi3=(2.*pi.*(pixelscal*alpha1.*(x3+dx3)+pixelscal*beta1.*(y3+dy3))*klam);
%         phi4=(2.*pi.*(pixelscal*alpha1.*(x4+dx4)+pixelscal*beta1.*(y4+dy4))*klam);
        %if beta1<round(sqrt((RR+1).^2-(alpha1).^2))&&beta1>round(sqrt((RR-1).^2-(alpha1).^2)) || -1*beta1<round(sqrt((RR+1).^2-(alpha1).^2))&&-1*beta1>round(sqrt((RR-1).^2-(alpha1).^2))  
        Vp1(1,number)=(cos(phi1)+1i.*sin(phi1));%x,y不应该这么加baseline，lambada和;望远镜本身有指向
        Vp2(1,number)=(cos(phi2)+1i.*sin(phi2));
        Vp3(1,number)=(cos(phi3)+1i.*sin(phi3));
        Vp4(1,number)=(cos(phi4)+1i.*sin(phi4));  
%         V1=V10*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V2=V20*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V3=V30*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         V4=V40*cos(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)))+1i.*sin(2.*pi/lambda.*(distance(alpha,pixelscal*alpha1,beta,pixelscal*beta1,rr)));
%         [V,W,I1,I2,I3,I4]=combiner(Vp1(1,number)+V11,Vp2(1,number)+V22,Vp3(1,number)+V33,Vp4(1,number)+V44,U);
%         [Vs,Ws,Is1,Is2,Is3,Is4]=combiner(V11,V22,V33,V44,U);
        [Vp,Wp,Ip1,Ip2,Ip3,Ip4]=combiner(Vp1(1,number),Vp2(1,number),Vp3(1,number),Vp4(1,number),U);%U不应该放在循环里面，应该是确定的值 设置最低阈值优化U10.^-3
              
%         Isave(1,number)=(I3-I4)*plambda;%+Isave(1,number);
        Iplanet(1,number)=(Ip3-Ip4)*I_planet+Iplanet(1,number);%+Iplanet(1,number);        
%         Isave1(1,number)=I3*plambda;%+Isave1(1,number);
%         Isave2(1,number)=I4*plambda;%+Isave2(1,number);  
        Istar1(1,number)=I11*plambda+Istar1(1,number);
        Istar2(1,number)=I22*plambda+Istar2(1,number);
        Istar3(1,number)=I33*plambda+Istar3(1,number);
        Istar4(1,number)=I44*plambda+Istar4(1,number);%+Istar(1,number); 
        Istar=Istar3(1,number)-Istar4(1,number);
        snoise(1,number)=abs(Istar3(1,number)+Istar4(1,number))+abs(Iplanet(1,number))+abs(Istar3(1,number)-Istar4(1,number)).^2;
        snrk(1,number)=abs(Iplanet(1,number))/sqrt(snoise(1,number));
%         else
%             Isave(1,number)=0+Isave(1,number);
%             Iplanet(1,number)=0+Iplanet(1,number);
%             snrk(1,number)=0;
%         end
        
%          snrk(1,number)=snr(abs(Iplanet(1,number)),abs((Isave(1,number))));
%         if snrk(1,number)>=60
%             kk=kk+1;
%             alphasn60(1,kk)=alpha1;
%             betasn60(1,kk)=beta1;
%         end   
% 
%          if snrk(1,number)>=180
%             kk1=kk1+1;
%             alphasn180(1,kk1)=alpha1;
%             betasn180(1,kk1)=beta1;
%         end
    end
end

end


% Imax2=max(Iplanet);
% locs1= find(Iplanet==Imax2); (50690,110038)(-73,90）（75，-162）

% [X,Y]=meshgrid(-n:n);
% Z=reshape(Isave,n*2+1,n*2+1);
% % Z1=reshape(Isave1,n*2+1,n*2+1);
% % Z2=reshape(Isave2,n*2+1,n*2+1);
% zs1=reshape(Istar1,n*2+1,n*2+1);
% zs2=reshape(Istar2,n*2+1,n*2+1);
% zs3=reshape(Istar3,n*2+1,n*2+1);
% zs4=reshape(Istar4,n*2+1,n*2+1);
% zp=reshape(Iplanet,n*2+1,n*2+1);
% zstar=reshape(Istar3-Istar4,n*2+1,n*2+1);
% zsnr=reshape(snrk,n*2+1,n*2+1);


% Temp(1,ksize)=Tem;
Lx=round((positionx-initial_position(1))/dposition+1);
Ly=round((positiony-initial_position(1))/dposition+1);
snrs(Lx,Ly)=snrk(1);



T=EspotperEsun(5785,3000,7,12);
% Tem
% num
% snrs(ksize)
 Iplanet_list(Lx,Ly)=Iplanet(1);
 Istar_list(Lx,Ly)=Istar(1);
 Istar4_list(Lx,Ly)=Istar4(1);
%  Noise_list(Lx,Ly)=abs(Istar(1))+sqrt(abs(Iplanet(1)));
end
end

snrs_save=snrs;
n_snr=length(initial_position);
snr_71=snrs(:,n_snr);
for ix=1:n_snr
    for iy=1:n_snr
if abs(snrs(ix,iy)-19.541052612030754)<1e-10&&(ix-(n_snr-1)/2)^2+(iy-(n_snr-1)/2)^2>=4900
    snrs(ix,iy)=0;
end
    end
end
% exceldata=[transpose(sizes),transpose(snrs),transpose(space)];
% [m,n]=size(exceldata);
% data_cell=mat2cell(exceldata,ones(m,1),ones(n,1));
% tiltle={'size','snr','space'};
% results=[tiltle;data_cell];
% s=xlswrite('spotsize.xls',results);
k_initial_position=1/10*initial_position;
save('E:\bin\Data\disk_M\M_1w_flare_10_1020.mat')
folderPath = 'D:\date\Output_acterr_ME';  % 替换为你想创建文件夹的路径
savePath= 'D:\date\Output_acterr_ME\changeposition.m';
savePath1 = 'D:\date\Output_acterr_ME\changeposition.eps';
if ~exist(folderPath, 'dir') % 检查目录是否存在
    mkdir(folderPath); % 如果目录不存在，创建它
end

% 打印提示信息
disp(['文件夹已创建: ', folderPath]);

figure (1)
surf(k_initial_position,k_initial_position,snrs)


set(gca,'fontsize',14); 
set(gcf,'color','w'); 
colormap(othercolor('PuBuGn4'));
% colormap(othercolor('RdYlBu4'));
shading flat
view([0,0,-1]);
xlabel('x/stellar radius')
ylabel('y/stellar radius')
zlabel(' SNR')
grid on
set(gca,'Layer','top')
colorbar
saveas(gcf, savePath1);
fprintf('图片1保存路径为: %s\n', savePath1);


% set(gca,'linewidth',1,'fontsize',12,'fontname','Times'); %set axis
% set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
% set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
% set(gca,'box','on');

figure(2)
surf(k_initial_position,k_initial_position,Istar_list)
shading flat
view([0,0,-1]);
xlabel('x/stellar radius')
ylabel('y/stellar radius')
zlabel(' Istar')
% set(gca,'linewidth',1,'fontsize',12,'fontname','Times'); %set axis
% set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
% set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
% set(gca,'box','on');


figure(3)
surf(k_initial_position,k_initial_position,Iplanet_list)
shading flat
view([0,0,-1]);
xlabel('x/Stellar Radius')
ylabel('y/Stellar Radius')
zlabel(' Iplanet')
% set(gca,'linewidth',1,'fontsize',12,'fontname','Times'); %set axis
% set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
% set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
% set(gca,'box','on');


% set(gca,'linewidth',1,'fontsize',12,'fontname','Times'); %set axis
% set(get(gca,'Children'),'LineWidth',1) % set plot linewidth
% set(gca,'XMinorTick','on','YMinorTick','on'); % show minor ticks
% set(gca,'box','on');




% figure(1)
% surf(xplot,yplot,zp)
% shading flat
% view([0,0,-1]);
% xlabel('Angular position \lambda/B')
% ylabel('Angular position \lambda/B')
% zlabel(' photons/pixel')
% title('Planetary Signal')
% 
% figure(2)
% surf(xplot,yplot,zstar)
% shading flat
% view([0,0,-1]);
% xlabel('Angular position \lambda/B')
% ylabel('Angular position \lambda/B')
% zlabel(' photons/pixel')
% title('Star Signal')
% 
% figure(3)
% surf(xplot,yplot,Z-zp)
% shading flat
% view([0,0,-1]);
% xlabel('Angular position \lambda/B')
% ylabel('Angular position \lambda/B')
% zlabel(' photons/pixel')
% title(' Signal')
% 
% 
% figure(4) 
% surf(xplot,yplot,zsnr)
% shading flat
% view([0,0,-1]);
% xlabel('Angular position \lambda/B')
% ylabel('Angular position \lambda/B')
% zlabel('SNR')
% c = colorbar;
% c.Label.String = 'SNR';
% title('SNR')
% 
% Obs_eff_60=size(alphasn60,2)/nn;
% Obs_eff_180=size(alphasn180,2)/nn;
% if Obs_eff_180<6e-4
% Obs_eff_180=0;
% end
%addpath(genpath('D:\Program Files\Polyspace\R2020b\bin\othercolor'))