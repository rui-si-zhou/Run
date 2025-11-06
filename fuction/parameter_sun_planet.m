params.star=input('请输入恒星光谱类型：1.Sun;2.M dwarf;');
params.planet=input('请输入行星类型：1.地球;2.木星');

params.minlam = 7e-6;   % 最小波长，单位 m
params.maxlam = 12e-6;  % 最大波长，单位 m
params.det_lambda=1e-6; 

if params.star==1
    % 读取整个文件
data = readmatrix('D:\pythonProject\spectrum_sun.txt');
% 提取第一列
firstColumn = data(:, 1);
SecondColumn = data(:, 2);
params.a1=firstColumn; %类太阳恒星光谱的位置，流量
params.a2=SecondColumn;%类太阳恒星光谱的位置，波长
end

if params.star==2
params.NB =262;%观测M矮星-地球系统的基线长度
data = readmatrix('D:\pythonProject\spectrum_proxima.txt');
% 提取第一列
firstColumn = data(:, 1);
SecondColumn = data(:, 2);
params.a1=firstColumn; %类太阳恒星光谱的位置，流量
params.a2=SecondColumn;%类太阳恒星光谱的位置，波长
params.D_star_planet=params.D_star_planet*0.0403;
params.Rstar=params.Rstar*0.15;
end


if params.planet==1
    params.M=csvread('D:\pythonProject\Earth_288K_modtran_1002.csv',0,0);%类地行星光谱的位置。
end

if params.planet==2
load('D:\pythonProject\Jupiter_wave_flux.mat');%类地行星光谱的位置。
params.M=matrix;
end
save('D:\Program Files\Polyspace\R2020b\bin\params_star_planet.mat', 'params');