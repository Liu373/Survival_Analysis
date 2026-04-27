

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






********* Time Varying ***********;

options mprint symbolgen;

data tv_dev_raw;
    call streaminit(12345);

    do id = 1 to 3000;

        base_score = rand("normal", 680, 40);
        base_util  = rand("uniform") * 0.55 + 0.10;
        base_dti   = rand("uniform") * 0.35 + 0.10;

        event_done = 0;

        do month = 1 to 12 while(event_done = 0);

            start = month - 1;
            stop  = month;

            score = max(500, min(820,
                     base_score - 4*(month-1) + rand("normal", 0, 10)));

            util  = max(0.01, min(0.99,
                     base_util + 0.04*(month-1) + rand("normal", 0, 0.05)));

            dti   = max(0.05, min(0.95,
                     base_dti + 0.015*(month-1) + rand("normal", 0, 0.03)));

            lp_true = -0.012*(score-680) + 1.40*util + 1.00*dti;

            /* true monthly baseline hazard increment in dev */
            delta_h0_true = 0.008 + 0.0008*month;

            /* interval event probability implied by Cox form */
            p_event = 1 - exp(-exp(lp_true) * delta_h0_true);

            u = rand("uniform");

            if u < p_event then do;
                event = 1;
                event_done = 1;
            end;
            else event = 0;

            output;
        end;
    end;

    drop month base_score base_util base_dti lp_true delta_h0_true u p_event event_done;
run;



data tv_oot_raw;
    call streaminit(54321);

    do id = 3001 to 4500;

        base_score = rand("normal", 665, 45);
        base_util  = rand("uniform") * 0.60 + 0.12;
        base_dti   = rand("uniform") * 0.40 + 0.12;

        event_done = 0;

        do month = 1 to 12 while(event_done = 0);

            start = month - 1;
            stop  = month;

            score = max(500, min(820,
                     base_score - 5*(month-1) + rand("normal", 0, 11)));

            util  = max(0.01, min(0.99,
                     base_util + 0.05*(month-1) + rand("normal", 0, 0.06)));

            dti   = max(0.05, min(0.95,
                     base_dti + 0.018*(month-1) + rand("normal", 0, 0.035)));

            lp_true = -0.012*(score-680) + 1.40*util + 1.00*dti;

            /* slightly worse OOT environment */
            delta_h0_true = 0.009 + 0.0010*month;

            p_event = 1 - exp(-exp(lp_true) * delta_h0_true);

            u = rand("uniform");

            if u < p_event then do;
                event = 1;
                event_done = 1;
            end;
            else event = 0;

            output;
        end;
    end;

    drop month base_score base_util base_dti lp_true delta_h0_true u p_event event_done;
run;




ods output ParameterEstimates=pe_dev;

proc phreg data=tv_dev_raw;
    model (start, stop)*event(0) = score util dti / ties=efron rl;
run;




proc sql noprint;
    select estimate into :b_score trimmed
    from pe_dev
    where Parameter = "score";

    select estimate into :b_util trimmed
    from pe_dev
    where Parameter = "util";

    select estimate into :b_dti trimmed
    from pe_dev
    where Parameter = "dti";
quit;

%put &=b_score &=b_util &=b_dti;



data refcov;
    score = 0;
    util  = 0;
    dti   = 0;
run;

proc phreg data=tv_dev_raw noprint;
    model (start, stop)*event(0) = score util dti / ties=efron;
    baseline covariates=refcov
             out=base_haz_dev
             cumulativehazard=H0
             timelist=1 2 3 4 5 6 7 8 9 10 11 12;
run;




data base_haz_dev2;
    set base_haz_dev;
    month = _TIME_;
    keep month H0;
run;

proc sort data=base_haz_dev2;
    by month;
run;

data base_haz_incr;
    set base_haz_dev2;
    by month;

    retain H0_prev 0;
    delta_H0 = H0 - H0_prev;
    H0_prev = H0;

    keep month H0 delta_H0;
run;

proc print data=base_haz_incr;
run;



proc sort data=tv_dev_raw;
    by stop;
run;

proc sort data=base_haz_incr;
    by month;
run;

data tv_dev_scored;
    merge tv_dev_raw(in=a) base_haz_incr(rename=(month=stop));
    by stop;
    if a;

    xb = (&b_score)*score + (&b_util)*util + (&b_dti)*dti;
    risk_score = exp(xb);

    p_pred = 1 - exp(-risk_score * delta_H0);
run;




proc sort data=tv_oot_raw;
    by stop;
run;

data tv_oot_scored;
    merge tv_oot_raw(in=a) base_haz_incr(rename=(month=stop));
    by stop;
    if a;

    xb = (&b_score)*score + (&b_util)*util + (&b_dti)*dti;
    risk_score = exp(xb);

    p_pred = 1 - exp(-risk_score * delta_H0);
run;





proc sql noprint;
    select count(distinct id) into :n_dev trimmed from tv_dev_raw;
    select count(distinct id) into :n_oot trimmed from tv_oot_raw;
quit;

%put &=n_dev &=n_oot;






proc sql;
    create table dev_curve as
    select stop as month,
           sum(p_pred) as expected_events,
           sum(event)  as actual_events
    from tv_dev_scored
    group by stop
    order by stop;
quit;

data dev_curve2;
    set dev_curve;
    retain cum_expected cum_actual 0;

    cum_expected + expected_events;
    cum_actual   + actual_events;

    pred_cum_rate = cum_expected / &n_dev;
    act_cum_rate  = cum_actual   / &n_dev;
run;

proc print data=dev_curve2;
run;





proc sql;
    create table oot_curve as
    select stop as month,
           sum(p_pred) as expected_events,
           sum(event)  as actual_events
    from tv_oot_scored
    group by stop
    order by stop;
quit;

data oot_curve2;
    set oot_curve;
    retain cum_expected cum_actual 0;

    cum_expected + expected_events;
    cum_actual   + actual_events;

    pred_cum_rate = cum_expected / &n_oot;
    act_cum_rate  = cum_actual   / &n_oot;
run;

proc print data=oot_curve2;
run;





proc sgplot data=oot_curve2;
    title "OOT cumulative default curve: actual vs predicted";

    series x=month y=pred_cum_rate / markers lineattrs=(thickness=2)
           legendlabel="Predicted cumulative default rate";
    series x=month y=act_cum_rate / markers lineattrs=(pattern=shortdash thickness=2)
           legendlabel="Actual cumulative default rate";

    xaxis label="Month";
    yaxis label="Cumulative default rate";
run;
title;





proc sgplot data=dev_curve2;
    title "Development cumulative default curve: actual vs predicted";

    series x=month y=pred_cum_rate / markers lineattrs=(thickness=2)
           legendlabel="Predicted cumulative default rate";
    series x=month y=act_cum_rate / markers lineattrs=(pattern=shortdash thickness=2)
           legendlabel="Actual cumulative default rate";

    xaxis label="Month";
    yaxis label="Cumulative default rate";
run;
title;







data curve_compare;
    set dev_curve2(in=a) oot_curve2(in=b);
    length sample $3 curve_type $9;

    if a then sample = "DEV";
    if b then sample = "OOT";

    curve_type = "Predicted";
    rate = pred_cum_rate;
    output;

    curve_type = "Actual";
    rate = act_cum_rate;
    output;

    keep sample month curve_type rate;
run;

proc sgplot data=curve_compare;
    title "Development vs OOT cumulative default curves";

    series x=month y=rate / group=sample lineattrs=(thickness=2)
           markers
           name="grp";

    where curve_type = "Actual";
    xaxis label="Month";
    yaxis label="Cumulative actual default rate";
run;
title;







data oot_curve_long;
    set oot_curve2;

    curve = "Predicted";
    rate = pred_cum_rate;
    output;

    curve = "Actual";
    rate = act_cum_rate;
    output;

    keep month curve rate;
run;

proc sgplot data=oot_curve_long;
    title "OOT cumulative default curve";

    series x=month y=rate / group=curve markers lineattrs=(thickness=2);

    xaxis label="Month";
    yaxis label="Cumulative default rate";
run;
title;





proc sql;
    create table oot_monthly_bt as
    select stop as month,
           count(*) as n_risk_intervals,
           sum(p_pred) as expected_events,
           sum(event)  as actual_events,
           mean(p_pred) as avg_pred_interval_pd,
           mean(event)  as obs_interval_dr
    from tv_oot_scored
    group by stop
    order by stop;
quit;

proc print data=oot_monthly_bt;
run;



























