clear all
N_noise=input('请输入需要考虑的噪声（1.探测器噪声；2.望远镜稳定性噪声；3.恒星活动性噪声;4.综合考虑噪声）：');
%相对目录和绝对目录

if N_noise==1
    run('D:\Program Files\Polyspace\R2020b\bin\fuction\parameters_noise');
     run('D:\Program Files\Polyspace\R2020b\bin\fuction\starIdate_Main.m');
    run('D:\Program Files\Polyspace\R2020b\bin\system erro\detection_erro');
elseif N_noise==2
    N_tele_noise=input('请输入需要考虑的望远镜稳定性噪声(1.指向误差；2.望远镜位置误差；)；');
    if N_tele_noise==1
       run('E:\Program\Noise_analyze\Dif_noise\telechange_point.m')
    elseif N_tele_noise==2
        run('E:\Program\Noise_analyze\Dif_noise\telechangeTele1.m')
%     elseif N_tele_noise==3
%         run('E:\Program\Noise_analyze\Dif_noise\telechangeT1T2.m')
%     elseif N_tele_noise==4
%         run('E:\Program\Noise_analyze\Dif_noise\telechangeT1T3.m')
    end
    
    elseif N_noise==3
        N_act_noise=input('请输入需要考虑的恒星活动性参数(1.恒星活动区域；2.恒星活动辐射面积；3.恒星活动辐射强度；)');
        N_star=input('请输入恒星光谱类型（1.类太阳恒星。2.M矮星。):');
        if N_act_noise==1&&N_star==1
             run('D:\Program Files\Polyspace\R2020b\bin\fuction\starIdate.m');
             run('D:\Program Files\Polyspace\R2020b\bin\act\changepositionall_S_E.m')
        elseif N_act_noise==1&&N_star==2
            run('D:\Program Files\Polyspace\R2020b\bin\fuction\starIdate_Mdawrf.m');
             run('D:\Program Files\Polyspace\R2020b\bin\act\changepositionall_ME.m')

          elseif N_act_noise==2&&N_star==1
             run('D:\Program Files\Polyspace\R2020b\bin\fuction\starIdate.m');
             run('D:\Program Files\Polyspace\R2020b\bin\act\changespotsize_SE.m');
           elseif N_act_noise==2&&N_star==2
            run('D:\Program Files\Polyspace\R2020b\bin\fuction\starIdate_Mdawrf.m');
             run('D:\Program Files\Polyspace\R2020b\bin\act\changespotsize_ME.m')
            elseif N_act_noise==3&&N_star==1
             run('D:\Program Files\Polyspace\R2020b\bin\fuction\starIdate.m');
             run('D:\Program Files\Polyspace\R2020b\bin\act\changetemp_flare_SE.m');
           elseif N_act_noise==3&&N_star==2
            run('D:\Program Files\Polyspace\R2020b\bin\fuction\starIdate_Mdawrf.m');
             run('D:\Program Files\Polyspace\R2020b\bin\act\changetemp_flare_ME.m')
        end  

        
        
        
    elseif N_noise==4
    run('D:\Program Files\Polyspace\R2020b\bin\fuction\parameters_noise');
    run('D:\Program Files\Polyspace\R2020b\bin\fuction\starIdate_Main.m');%Pre_program\saveIstar的存储目录
    run('D:\Program Files\Polyspace\R2020b\bin\sunspot\combiner_noise');
end