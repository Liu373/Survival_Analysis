

options mprint symbolgen;

data dev_raw;
    call streaminit(12345);

    do id = 1 to 3000;

        /* 模拟一些 borrower/account characteristics */
        score = rand("normal", 680, 50);        /* 信用分 */
        util  = rand("uniform");                /* utilization: 0~1 */
        dti   = rand("uniform") * 0.7 + 0.1;    /* 0.1~0.8 */
        age   = rand("integer", 6, 72);         /* 账户月份数 */

        /* 做一点边界截断，避免极端值 */
        if score < 500 then score = 500 + rand("uniform")*20;
        if score > 820 then score = 820 - rand("uniform")*20;

        /* 构造 latent risk，分数越高风险越低，util/dti越高风险越高 */
        linpred = -0.015*(score-680) + 1.8*util + 1.3*dti - 0.01*age;

        /* 把 latent risk 转成 monthly hazard 强度的大致 proxy */
        base_h = 0.015;  /* baseline monthly hazard */
        hazard = base_h * exp(linpred);

        /* 模拟 default time:
           为简单起见，近似使用指数等待时间 */
        u = rand("uniform");
        true_t = ceil(-log(u)/hazard);

        /* administrative censoring at 24 months */
        censor_t = 24;

        time = min(true_t, censor_t);

        if true_t <= censor_t then event = 1;
        else event = 0;

        output;
    end;
run;




data oot_raw;
    call streaminit(54321);

    do id = 3001 to 4500;

        /* OOT分布略差一些，模拟 drift */
        score = rand("normal", 665, 55);
        util  = min(1, rand("uniform")*1.05);
        dti   = rand("uniform") * 0.75 + 0.12;
        age   = rand("integer", 6, 72);

        if score < 500 then score = 500 + rand("uniform")*20;
        if score > 820 then score = 820 - rand("uniform")*20;

        linpred = -0.015*(score-680) + 1.8*util + 1.3*dti - 0.01*age;

        /* 假设OOT坏账环境稍微更差 */
        base_h = 0.018;
        hazard = base_h * exp(linpred);

        u = rand("uniform");
        true_t = ceil(-log(u)/hazard);

        censor_t = 24;

        time = min(true_t, censor_t);

        if true_t <= censor_t then event = 1;
        else event = 0;

        output;
    end;
run;




/***** Check the Event Rate ******/
proc means data=dev_raw mean p25 median p75;
    var score util dti age time event;
run;

proc means data=oot_raw mean p25 median p75;
    var score util dti age time event;
run;



proc phreg data=dev_raw;
    model time*event(0) = score util dti age / ties=efron rl;
    baseline out=dev_base survival=surv xbeta=xbeta;
run;




