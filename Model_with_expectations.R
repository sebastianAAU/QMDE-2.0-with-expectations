################################################################################
# Model_with_expectations.R
# SFC model of Denmark with expectations: 18 behavioral equations, three of them for the expectation
# indicators (business sentiment, consumer confidence and expected prices)
#
# The script builds the model (Model_exp) and simulates it over 2001Q1-2026Q2 (Model_exp_Baseline)
################################################################################

# Working directory: the folder that holds this script and Data_DK_SFC.csv (in RStudio: Session >
# Set Working Directory > To Source File Location)
if (!file.exists("Data_DK_SFC.csv")) stop("Data_DK_SFC.csv is not in the working directory: set it to the folder that holds this script.")

library(bimets)

# Data of the model: quarterly series, 1999Q1-2026Q2. In some countries Excel saves csv files with
# semicolons and decimal commas: read.csv2 reads that format
if (grepl(";", readLines("Data_DK_SFC.csv", n = 1))) {
  data <- read.csv2("Data_DK_SFC.csv")
} else {
  data <- read.csv("Data_DK_SFC.csv")
}

# The VIX index is not in the file, because it cannot be redistributed: it has to be added first
if (nrow(data) != 110 || !is.numeric(data$VIX) || anyNA(data$VIX)) stop("Data_DK_SFC.csv needs the 110 quarterly values of the VIX index in the column VIX: see 'Add the VIX index' in README.md.")

##### Step 1: We specify the model #####

Model_exp.txt <- "MODEL

COMMENT> SFC MODEL OF DENMARK WITH EXPECTATIONS (18 BEHAVIORAL EQUATIONS, INCLUDING 3 EXPECTATION INDICATORS)

COMMENT> ================================================================
COMMENT> ACCOUNTING IDENTITIES
COMMENT> ================================================================

COMMENT> GDP
IDENTITY> Y
EQ> Y = C + I + CH_INV + G + X - M

COMMENT> Aggregate Investment
IDENTITY> I
EQ> I = Ih + Infc + Ifc + Ig

COMMENT> Change in Inventories (nominal)
IDENTITY> CH_INV
EQ> CH_INV = YP + TP - (C + G + I + X - M)

COMMENT> Net Taxes on Products
IDENTITY> TP
EQ> TP = tau_p * YP

COMMENT> Net Taxes on Production
IDENTITY> TY
EQ> TY = tau_y * YP

COMMENT> Net Indirect Taxes
IDENTITY> NIT
EQ> NIT = TP + TY

COMMENT> Wage Bill (W * L): compensation of employees received by households
IDENTITY> WB
EQ> WB = W * L

COMMENT> Net compensation of employees paid to the rest of the world
IDENTITY> WBrw
EQ> WBrw = omega_rw * WB

COMMENT> Gross operating surplus and mixed income of the whole economy
IDENTITY> OS
EQ> OS = Y - NIT - WB - WBrw

COMMENT> Gross operating surplus of households
IDENTITY> GOS_h
EQ> GOS_h = theta_h * OS

COMMENT> Mixed income (households)
IDENTITY> MI_h
EQ> MI_h = theta_mi * OS

COMMENT> Gross operating surplus of FCs
IDENTITY> GOS_fc
EQ> GOS_fc = theta_fc * OS

COMMENT> Gross operating surplus of the government
IDENTITY> GOS_g
EQ> GOS_g = theta_g * OS

COMMENT> Gross operating surplus of NFCs: the rest
IDENTITY> GOS_nfc
EQ> GOS_nfc = OS - GOS_h - MI_h - GOS_fc - GOS_g

COMMENT> Net interest received by households
IDENTITY> INTh
EQ> INTh = TSLAG(iL_eff,1)/4*TSLAG(Lh,1)+TSLAG(iB_eff,1)/4*TSLAG(Bh,1)

COMMENT> Net interest received by NFCs
IDENTITY> INTnfc
EQ> INTnfc = TSLAG(iL_eff,1)/4*TSLAG(Lnfc,1)+TSLAG(iB_eff,1)/4*TSLAG(Bnfc,1)

COMMENT> Net interest received by FCs
IDENTITY> INTfc
EQ> INTfc = TSLAG(iL_eff,1)/4*TSLAG(Lfc,1)+TSLAG(iB_eff,1)/4*TSLAG(Bfc,1)

COMMENT> Net interest received by the government
IDENTITY> INTg
EQ> INTg = TSLAG(iL_eff,1)/4*TSLAG(Lg,1)+TSLAG(iB_eff,1)/4*TSLAG(Bg,1)

COMMENT> Net interest received by the rest of the world
IDENTITY> INTrw
EQ> INTrw = TSLAG(iL_eff,1)/4*TSLAG(Lrw,1)+TSLAG(iB_eff,1)/4*TSLAG(Brw,1)

COMMENT> Direct Taxes Households: household net interest is taxed at tau_h when it is positive and at
COMMENT> tau_int when it is negative (deduction). (INTh+ABS(INTh))/2 is INTh when it is positive and
COMMENT> 0 otherwise; (INTh-ABS(INTh))/2 is INTh when it is negative and 0 otherwise
IDENTITY> Th
EQ> Th = tau_h * (WB+GOS_h+MI_h+Ph+(INTh+ABS(INTh))/2) + tau_int * (INTh-ABS(INTh))/2

COMMENT> Direct Taxes NFC
IDENTITY> Tnfc
EQ> Tnfc = tau_nfc * (GOS_nfc+INTnfc)

COMMENT> Direct Taxes FC
IDENTITY> Tfc
EQ> Tfc = tau_fc * (GOS_fc+INTfc)

COMMENT> Direct Taxes Government
IDENTITY> Tg
EQ> Tg = Th+Tnfc+Tfc

COMMENT> Other Transactions Government
IDENTITY> OTg
EQ> OTg = -(OTh+OTnfc+OTfc+OTrw)

COMMENT> Households Disposable Income
IDENTITY> YD
EQ> YD = WB+GOS_h+MI_h+INTh+Ph+OTh-Th

COMMENT> Households Net Lending
IDENTITY> NLh
EQ> NLh = YD-C-Ih

COMMENT> NFC Net Lending
IDENTITY> NLnfc
EQ> NLnfc = GOS_nfc+INTnfc+Pnfc+OTnfc-Tnfc-Infc-CH_INV

COMMENT> FC Net Lending
IDENTITY> NLfc
EQ> NLfc = GOS_fc+INTfc+Pfc+OTfc-Tfc-Ifc

COMMENT> Nominal government consumption
IDENTITY> G
EQ> G = g * pgov

COMMENT> Net Lending Government
IDENTITY> NLg
EQ> NLg = Tg+NIT+GOS_g+INTg+Pg+OTg-G-Ig

COMMENT> Net Lending Rest of the World
IDENTITY> NLrw
EQ> NLrw = -X+M+WBrw+INTrw+Prw+OTrw

COMMENT> ================================================================
COMMENT> FINANCIAL TRANSACTIONS
COMMENT> ================================================================

COMMENT> Other Financial Instruments Transactions Households
IDENTITY> Oh_tx
EQ> Oh_tx = NLh - Eh_tx - Bh_tx - Lh_tx

COMMENT> Other Financial Instruments Transactions NFC
IDENTITY> Onfc_tx
EQ> Onfc_tx = NLnfc - Enfc_tx - Bnfc_tx - Lnfc_tx

COMMENT> FC supply of Loans
IDENTITY> Lfc_tx
EQ> Lfc_tx = -(Lh_tx+Lnfc_tx+Lg_tx+Lrw_tx)

COMMENT> Securities Transactions Government
IDENTITY> Bg_tx
EQ> Bg_tx = NLg - Lg_tx - Eg_tx - Og_tx

COMMENT> FC transactions of Securities
IDENTITY> Bfc_tx
EQ> Bfc_tx = -(Bh_tx+Bnfc_tx+Bg_tx+Brw_tx)

COMMENT> FC transactions of Other financial instruments
IDENTITY> Ofc_tx
EQ> Ofc_tx = -(Oh_tx+Onfc_tx+Og_tx+Orw_tx)

COMMENT> RoW Transactions of Other Financial Instruments
IDENTITY> Orw_tx
EQ> Orw_tx = NLrw - Lrw_tx - Erw_tx - Brw_tx

COMMENT> Equity Transactions NFC
IDENTITY> Enfc_tx
EQ> Enfc_tx = -(Eh_tx+Efc_tx+Eg_tx+Erw_tx)

COMMENT> Redundant Equation
IDENTITY> redundant
EQ> redundant = NLfc - Lfc_tx - Efc_tx - Bfc_tx - Ofc_tx

COMMENT> ================================================================
COMMENT> STOCK ACCUMULATION - FINANCIAL
COMMENT> ================================================================

COMMENT> Households Stock of O
IDENTITY> Oh
EQ> Oh = TSLAG(Oh,1) + Oh_tx + R_O_h

COMMENT> FC Stock of O
IDENTITY> Ofc
EQ> Ofc = TSLAG(Ofc,1) + Ofc_tx + R_O_fc

COMMENT> FC Stock of Loans
IDENTITY> Lfc
EQ> Lfc = TSLAG(Lfc,1) + Lfc_tx + R_L_fc

COMMENT> NFC Stock of Equity
IDENTITY> Enfc
EQ> Enfc = TSLAG(Enfc,1) + Enfc_tx + R_E_nfc

COMMENT> Government Stock of Securities
IDENTITY> Bg
EQ> Bg = TSLAG(Bg,1) + Bg_tx + R_B_g

COMMENT> FC Stock of Securities
IDENTITY> Bfc
EQ> Bfc = TSLAG(Bfc,1) + Bfc_tx + R_B_fc

COMMENT> NFC Stock of Other Financial Instruments
IDENTITY> Onfc
EQ> Onfc = TSLAG(Onfc,1) + Onfc_tx + R_O_nfc

COMMENT> RoW Stock of Other Financial Instruments
IDENTITY> Orw
EQ> Orw = TSLAG(Orw,1) + Orw_tx + R_O_rw

COMMENT> Households Stock of Equity
IDENTITY> Eh
EQ> Eh = TSLAG(Eh,1) + Eh_tx + R_E_h

COMMENT> NFC Stock of Securities
IDENTITY> Bnfc
EQ> Bnfc = TSLAG(Bnfc,1) + Bnfc_tx + R_B_nfc

COMMENT> FC Stock of Equity
IDENTITY> Efc
EQ> Efc = TSLAG(Efc,1) + Efc_tx + R_E_fc

COMMENT> Government Stock of Loans
IDENTITY> Lg
EQ> Lg = TSLAG(Lg,1) + Lg_tx + R_L_g

COMMENT> Government Stock of Equity
IDENTITY> Eg
EQ> Eg = TSLAG(Eg,1) + Eg_tx + R_E_g

COMMENT> Government Stock of Other Financial Instruments
IDENTITY> Og
EQ> Og = TSLAG(Og,1) + Og_tx + R_O_g

COMMENT> RoW Stock of Loans
IDENTITY> Lrw
EQ> Lrw = TSLAG(Lrw,1) + Lrw_tx + R_L_rw

COMMENT> RoW Stock of Equity
IDENTITY> Erw
EQ> Erw = TSLAG(Erw,1) + Erw_tx + R_E_rw

COMMENT> RoW Stock of Securities
IDENTITY> Brw
EQ> Brw = TSLAG(Brw,1) + Brw_tx + R_B_rw

COMMENT> ================================================================
COMMENT> 1. CONSUMPTION EQUATION (estimated in logs)
COMMENT> ================================================================

COMMENT> Households Nominal stock of wealth
IDENTITY> WH
EQ> WH = Bh + Lh + Eh + Oh

COMMENT> Households real stock of wealth
IDENTITY> wh
EQ> wh = WH / pc

COMMENT> Effective interest rates on bonds
IDENTITY> iB_eff
EQ> iB_eff = TSLAG(iB_eff,1) + (iB - TSLAG(iB,20)) / 20

COMMENT> Effective interest rates on loans
IDENTITY> iL_eff
EQ> iL_eff = TSLAG(iL_eff,1) + (iL - TSLAG(iL,8)) / 8

COMMENT> Real interest rate
IDENTITY> rB
EQ> rB = iB - pi_rate

COMMENT> Real disposable income
IDENTITY> yd
EQ> yd = YD / pc

COMMENT> Real disposable income (s.a.)
IDENTITY> yd_sa
EQ> yd_sa = yd - yd_s

COMMENT> Error correction term for real consumption
IDENTITY> ect_c
EQ> ect_c = LOG(c_sa) - (5.270773868 + 0.4335372383 * LOG(yd_sa) + 0.09796138066 * LOG(wh) - 0.7734228265 * ur_sa + 0.06143212128 * LOG(conf))

COMMENT> Real Consumption (s.a., log) - ECM
IDENTITY> c_sa
EQ> LOG(c_sa) = LOG(TSLAG(c_sa,1)) + 0.001719072853 - 0.2988198581 * (LOG(TSLAG(c_sa,1)) - LOG(TSLAG(c_sa,2))) - 0.3871261907 * (LOG(TSLAG(c_sa,2)) - LOG(TSLAG(c_sa,3))) + 0.1895653032 * (LOG(yd_sa) - LOG(TSLAG(yd_sa,1))) + 0.07270399992 * (LOG(Eh / pc) - LOG(TSLAG(Eh,1) / TSLAG(pc,1))) + 0.2702996239 * (LOG(-1 * Lh / pc) - LOG(-1 * TSLAG(Lh,1) / TSLAG(pc,1))) - 2.372354753 * (ur_sa - TSLAG(ur_sa,1)) + 0.0003394644365 * (exp_pc - TSLAG(exp_pc,1)) - 0.2574120009 * TSLAG(ect_c,1)

COMMENT> Real consumption
IDENTITY> c
EQ> c = c_sa + c_s

COMMENT> Nominal consumption
IDENTITY> C
EQ> C = c * pc

COMMENT> ================================================================
COMMENT> 2. IMPORT EQUATION (estimated in logs)
COMMENT> ================================================================

COMMENT> Real GDP
IDENTITY> y
EQ> y = c + i + ch_inv + g + x - m

COMMENT> Real GDP (s.a.)
IDENTITY> y_sa
EQ> y_sa = y - y_s

COMMENT> Error correction term for imports
IDENTITY> ect_m
EQ> ect_m = LOG(m_sa) - (-16.09765938 + 2.184510619 * LOG(y_sa) + 1.242662241 * LOG(prod_gap_sa))

COMMENT> Real imports (s.a., log) - ECM
IDENTITY> m_sa
EQ> LOG(m_sa) = LOG(TSLAG(m_sa,1)) + 0.007315693173 + 1.041020723 * (LOG(y_sa) - LOG(TSLAG(y_sa,1))) - 0.09293016074 * dummy_m09 - 0.09025635055 * TSLAG(ect_m,1)

COMMENT> Real imports
IDENTITY> m
EQ> m = m_sa + m_s

COMMENT> Nominal imports
IDENTITY> M
EQ> M = m * pm

COMMENT> ================================================================
COMMENT> 3. INVESTMENT RATE EQUATION
COMMENT> ================================================================

COMMENT> Profit share
IDENTITY> ps
EQ> ps = (OS - MI_h) / (Y - NIT)

COMMENT> Profit share (s.a.)
IDENTITY> ps_sa
EQ> ps_sa = ps - ps_s

COMMENT> Expected profit share (s.a.): last quarter's profit share scaled by business sentiment
IDENTITY> ps_e_sa
EQ> ps_e_sa = TSLAG(ps_sa,1) * sentiment / 100

COMMENT> Capacity utilization (production at an annual rate over last quarter's real capital stock)
IDENTITY> u
EQ> u = 4 * yp / TSLAG(knfc,1)

COMMENT> Capacity utilization (s.a.)
IDENTITY> u_sa
EQ> u_sa = u - u_s

COMMENT> Real NFC capital stock
IDENTITY> knfc
EQ> knfc = Knfc / pinv

COMMENT> Nominal NFC capital stock accumulation
IDENTITY> Knfc
EQ> Knfc = TSLAG(Knfc,1) + Infc - DEPnfc + OCKnfc

COMMENT> NFC depreciation: a share of last quarter's stock
IDENTITY> DEPnfc
EQ> DEPnfc = dep_rate_nfc * TSLAG(Knfc,1)

COMMENT> Other changes in the NFC capital stock: revaluation at the investment deflator plus other changes (share of last quarter's stock)
IDENTITY> OCKnfc
EQ> OCKnfc = TSLAG(Knfc,1) * (pinv / TSLAG(pinv,1) - 1) + other_rate_nfc * TSLAG(Knfc,1)

COMMENT> Nominal NFC investment
IDENTITY> Infc
EQ> Infc = infc * pinv

COMMENT> Real NFC investment (accumulation rate times last quarter's real capital stock)
IDENTITY> infc
EQ> infc = ik * TSLAG(knfc,1)

COMMENT> Real GFCF
IDENTITY> i
EQ> i = I / pinv

COMMENT> Error correction term for investment rate
IDENTITY> ect_ik
EQ> ect_ik = ik_sa - (-0.117630347 + 0.01445812388 * ps_e_sa + 0.1022616264 * prod_gap_sa + 0.09176515098 * u_sa)

COMMENT> Investment rate (s.a.) - ECM
IDENTITY> ik_sa
EQ> ik_sa = TSLAG(ik_sa,1) + 0.0006115453799 - 0.4860654896 * (TSLAG(ik_sa,1) - TSLAG(ik_sa,2)) - 0.2529840852 * (TSLAG(ik_sa,2) - TSLAG(ik_sa,3)) + 0.02346246968 * (u_sa - TSLAG(u_sa,1)) - 0.04041256626 * (TSLAG(rB,3) - TSLAG(rB,4)) - 0.00002828679368 * TSLAG(VIX,2) + 0.002633087601 * (LOG(TSLAG(sentiment,1)) - LOG(TSLAG(sentiment,2))) - 0.2527761428 * TSLAG(ect_ik,1)

COMMENT> Investment rate
IDENTITY> ik
EQ> ik = ik_sa + ik_s

COMMENT> ================================================================
COMMENT> 4. PRODUCTION EQUATION (expected sales plus planned inventory investment, in logs)
COMMENT> ================================================================

COMMENT> Production (s.a., log)
IDENTITY> yp_sa
EQ> LOG(yp_sa) = LOG(TSLAG(sb_sa,1)) - 0.1358312202 + 0.8870473566 * (LOG(sb_sa) - LOG(TSLAG(sb_sa,1))) + 0.2442838729 * (TSLAG(ch_inv_sa,1) / TSLAG(yp_sa,1)) + 0.03066302201 * LOG(TSLAG(sentiment,1)) + 0.01146950645 * dummy_yp2 - 0.01519939617 * dummy_covid1 + 0.02894733724 * dummy_covid2

COMMENT> Production
IDENTITY> yp
EQ> yp = yp_sa + yp_s

COMMENT> Production (nominal)
IDENTITY> YP
EQ> YP = yp * py

COMMENT> Real sales
IDENTITY> s
EQ> s = c + i + g + x - m

COMMENT> Real sales (s.a.)
IDENTITY> s_sa
EQ> s_sa = s - s_s

COMMENT> Real sales at basic prices (net taxes on products and the statistical discrepancy taken out)
IDENTITY> sb
EQ> sb = s - tp + disc

COMMENT> Real sales at basic prices (s.a.)
IDENTITY> sb_sa
EQ> sb_sa = sb - sb_s

COMMENT> Change in inventories (real)
IDENTITY> ch_inv
EQ> ch_inv = yp + tp - s - disc

COMMENT> Real change in inventories (s.a.)
IDENTITY> ch_inv_sa
EQ> ch_inv_sa = ch_inv - ch_inv_s

COMMENT> Employment
IDENTITY> L
EQ> L = yp / prod

COMMENT> Labor force (s.a.): grows with employment
IDENTITY> LF_sa
EQ> LOG(LF_sa) = LOG(TSLAG(LF_sa,1)) + 0.0004701909004 + 0.5094853904 * (LOG(L_sa) - LOG(TSLAG(L_sa,1)))

COMMENT> Labor force
IDENTITY> LF
EQ> LF = LF_sa + LF_s

COMMENT> Unemployment rate
IDENTITY> ur
EQ> ur = (LF - L) / LF

COMMENT> Unemployment rate (s.a.)
IDENTITY> ur_sa
EQ> ur_sa = ur - ur_s

COMMENT> ================================================================
COMMENT> 5. EXPECTATION INDICATORS (dynamic equations, no long run)
COMMENT> ================================================================

COMMENT> 5a. Business sentiment (log)
IDENTITY> sentiment
EQ> LOG(sentiment) = 1.486869467 + 1.048159332 * LOG(TSLAG(sentiment,1)) - 0.3235012531 * LOG(TSLAG(sentiment,2)) + 0.7041430154 * (LOG(s_sa) - LOG(TSLAG(s_sa,1))) + 0.579871527 * (LOG(TSLAG(s_sa,1)) - LOG(TSLAG(s_sa,2))) - 0.07688307104 * LOG(VIX) - 0.4549045473 * dummy_sent1 + 0.4070264634 * dummy_sent2

COMMENT> 5b. Consumer confidence (log of the index conf = 100 + cons_conf), AR(1,4) errors
IDENTITY> conf
EQ> LOG(conf) = 1.648483029 + 0.9196398568 * LOG(TSLAG(conf,1)) - 0.2482561579 * LOG(TSLAG(conf,2)) - 1.33834784 * pi_rate - 0.0362413118 * LOG(VIX) - 0.128335638 * dummy_sent1 - 0.0327617908 * dummy_conf1 - 0.01843850958 * dummy_conf2 - 0.1340340545 * dummy_conf3 + 0.06635074623 * TSLAG(u_conf,1) + 0.4224746846 * TSLAG(u_conf,4)

COMMENT> Structural error of the confidence equation
IDENTITY> u_conf
EQ> u_conf = LOG(conf) - (1.648483029 + 0.9196398568 * LOG(TSLAG(conf,1)) - 0.2482561579 * LOG(TSLAG(conf,2)) - 1.33834784 * pi_rate - 0.0362413118 * LOG(VIX) - 0.128335638 * dummy_sent1 - 0.0327617908 * dummy_conf1 - 0.01843850958 * dummy_conf2 - 0.1340340545 * dummy_conf3)

COMMENT> 5c. Expected prices: net balance, next 12 months vs past 12 months, AR(2) error
IDENTITY> exp_pc
EQ> exp_pc = 2.867397404 + 0.8894813341 * TSLAG(exp_pc,1) - 127.6077702 * pi_rate + 190.5595037 * (pi_rate - TSLAG(pi_rate,1)) + 21.73473965 * (LOG(WTI) - LOG(TSLAG(WTI,1))) + 126.0175706 * (TSLAG(u_sa,1) - TSLAG(u_sa,2)) + 32.52487116 * dummy_ep1 + 0.3120444689 * TSLAG(u_ep,2)

COMMENT> Structural error of the expected-prices equation
IDENTITY> u_ep
EQ> u_ep = exp_pc - (2.867397404 + 0.8894813341 * TSLAG(exp_pc,1) - 127.6077702 * pi_rate + 190.5595037 * (pi_rate - TSLAG(pi_rate,1)) + 21.73473965 * (LOG(WTI) - LOG(TSLAG(WTI,1))) + 126.0175706 * (TSLAG(u_sa,1) - TSLAG(u_sa,2)) + 32.52487116 * dummy_ep1)

COMMENT> ================================================================
COMMENT> 6. EMPLOYMENT EQUATION (estimated in logs); productivity = production / employment
COMMENT> ================================================================

COMMENT> Error correction term for employment
IDENTITY> ect_L
EQ> ect_L = LOG(L_sa) - (8.577649844 + 0.6302590376 * LOG(yp_sa) - 0.129666456 * LOG(knfc))

COMMENT> Employment (s.a., log) - ECM
IDENTITY> L_sa
EQ> LOG(L_sa) = LOG(TSLAG(L_sa,1)) - 0.06676054174 + 0.006644124195 * (LOG(TSLAG(L_sa,1)) - LOG(TSLAG(L_sa,2))) + 0.3084781674 * (LOG(yp_sa) - LOG(TSLAG(yp_sa,1))) + 0.05415162296 * (LOG(TSLAG(yp_sa,1)) - LOG(TSLAG(yp_sa,2))) + 0.01456847451 * LOG(TSLAG(sentiment,1)) - 0.04540024182 * TSLAG(ect_L,1) + 0.02311249563 * dummy_prod1

COMMENT> Productivity (s.a.)
IDENTITY> prod_sa
EQ> prod_sa = yp_sa / L_sa

COMMENT> Productivity
IDENTITY> prod
EQ> prod = prod_sa + prod_s

COMMENT> Productivity gap with the US (US over Danish productivity)
IDENTITY> prod_gap
EQ> prod_gap = prod_us / prod

COMMENT> Productivity gap (s.a.)
IDENTITY> prod_gap_sa
EQ> prod_gap_sa = prod_gap - prod_gap_s

COMMENT> ================================================================
COMMENT> 7. INVENTORIES
COMMENT> ================================================================

COMMENT> Net taxes on products (real terms)
IDENTITY> tp
EQ> tp = TP / ptp

COMMENT> ================================================================
COMMENT> 8. CONSUMER PRICES EQUATION (estimated in logs)
COMMENT> ================================================================

COMMENT> Consumer price deflator
IDENTITY> pc
EQ> pc = pc_bp * (1 + tau_y) * (1 + tau_p)

COMMENT> Consumer price at basic prices
IDENTITY> pc_bp
EQ> pc_bp = pc_bp_sa + pc_bp_s

COMMENT> Unit labor cost
IDENTITY> ULC
EQ> ULC = W / prod

COMMENT> Unit labor cost (s.a.)
IDENTITY> ULC_sa
EQ> ULC_sa = ULC - ULC_s

COMMENT> Consumer price (s.a.)
IDENTITY> pc_sa
EQ> pc_sa = pc - pc_s

COMMENT> Annual inflation rate
IDENTITY> pi_rate
EQ> pi_rate = (pc - TSLAG(pc,4)) / TSLAG(pc,4)

COMMENT> Error correction term for consumer prices
IDENTITY> ect_pc
EQ> ect_pc = LOG(pc_bp_sa) - (-0.2270925629 + 0.8341012871 * LOG(ULC_sa) + 0.04520053157 * LOG(WTI) + 0.1960340665 * LOG(E))

COMMENT> Consumer price at basic prices (s.a., log) - ECM
IDENTITY> pc_bp_sa
EQ> LOG(pc_bp_sa) = LOG(TSLAG(pc_bp_sa,1)) + 0.0009381385919 - 0.2905534895 * (LOG(TSLAG(pc_bp_sa,1)) - LOG(TSLAG(pc_bp_sa,2))) - 0.3889062171 * (LOG(TSLAG(pc_bp_sa,2)) - LOG(TSLAG(pc_bp_sa,3))) + 0.009720401213 * (LOG(WTI) - LOG(TSLAG(WTI,1))) + 0.00939027426 * (LOG(TSLAG(WTI,2)) - LOG(TSLAG(WTI,3))) + 0.04890310497 * (LOG(E) - LOG(TSLAG(E,1))) + 0.3073044977 * TSLAG(pi_rate,1) + 0.0001251298864 * TSLAG(exp_pc,1) + 0.02813574801 * (LOG(TSLAG(sentiment,1)) - LOG(TSLAG(sentiment,2))) - 0.2097975808 * TSLAG(ect_pc,1)

COMMENT> Deflators
IDENTITY> pinv
EQ> pinv = mu_pinv * pc

IDENTITY> pm
EQ> pm = mu_pm * pc

IDENTITY> py
EQ> py = mu_py * pc

IDENTITY> ptp
EQ> ptp = mu_ptp * pc

IDENTITY> px
EQ> px = mu_px * pc

IDENTITY> pgov
EQ> pgov = mu_pgov * pc

COMMENT> ================================================================
COMMENT> 9. WAGES EQUATION (estimated in logs)
COMMENT> ================================================================

COMMENT> Error correction term for wages
IDENTITY> ect_w
EQ> ect_w = LOG(W_sa) - (LOG(pc_sa) + LOG(prod_sa) - 0.541259403 - 0.8010215175 * ur_sa)

COMMENT> Nominal wage (s.a., log) - ECM
IDENTITY> W_sa
EQ> LOG(W_sa) = LOG(TSLAG(W_sa,1)) + 0.004883800218 - 0.0382811109 * (LOG(TSLAG(W_sa,1)) - LOG(TSLAG(W_sa,2))) + 0.118533924 * (LOG(TSLAG(W_sa,2)) - LOG(TSLAG(W_sa,3))) + 0.1239218419 * (LOG(pc_sa) - LOG(TSLAG(pc_sa,1))) + 0.1977739991 * (LOG(prod_sa) - LOG(TSLAG(prod_sa,1))) - 0.2271003677 * (u_sa - TSLAG(u_sa,1)) - 0.03914014538 * TSLAG(ect_w,1) - 0.02552490393 * dummy_w1 + 0.0315532508 * dummy_w2 + 0.0170779485 * dummy_w3

COMMENT> Nominal wage
IDENTITY> W
EQ> W = W_sa + W_s

COMMENT> ================================================================
COMMENT> 10. EXPORT EQUATION (estimated in logs)
COMMENT> ================================================================

COMMENT> Error correction term for exports
IDENTITY> ect_x
EQ> ect_x = LOG(x_sa) - (-1.853185199 + 1.467695753 * LOG(y_us))

COMMENT> Real exports (s.a., log) - ECM
IDENTITY> x_sa
EQ> LOG(x_sa) = LOG(TSLAG(x_sa,1)) + 0.007745370629 + 0.4109543136 * (LOG(y_us) - LOG(TSLAG(y_us,1))) - 0.8107042942 * (LOG(prod_gap_sa) - LOG(TSLAG(prod_gap_sa,1))) - 0.3047033693 * (LOG(TSLAG(prod_gap_sa,2)) - LOG(TSLAG(prod_gap_sa,3))) - 0.2471406257 * TSLAG(ect_x,1)

COMMENT> Real exports
IDENTITY> x
EQ> x = x_sa + x_s

COMMENT> Nominal exports
IDENTITY> X
EQ> X = x * px

COMMENT> ================================================================
COMMENT> 11. HOUSEHOLD BOND DEMAND EQUATION
COMMENT> ================================================================

COMMENT> Nominal disposable income (s.a.)
IDENTITY> YD_sa
EQ> YD_sa = yd_sa * pc_sa

COMMENT> Error correction term for bond demand
IDENTITY> ect_BHWH
EQ> ect_BHWH = BH_WH - (-0.0218119523 + 0.5151695354 * iB - 0.1823192711 * i_us + 0.762465722 * (YD_sa / WH) - 0.0002364901302 * exp_pc)

COMMENT> Bond demand as share of wealth - ECM
IDENTITY> BH_WH
EQ> BH_WH = TSLAG(BH_WH,1) - 0.02843085174 - 0.01993436123 * (TSLAG(BH_WH,1) - TSLAG(BH_WH,2)) - 0.08432223166 * (TSLAG(BH_WH,2) - TSLAG(BH_WH,3)) + 0.2081285644 * (TSLAG(BH_WH,3) - TSLAG(BH_WH,4)) + 0.1934229209 * (TSLAG(BH_WH,4) - TSLAG(BH_WH,5)) - 0.09389158553 * (i_us - TSLAG(i_us,1)) + 0.4350709436 * (TSLAG(iB,2) - TSLAG(iB,3)) + 0.3727087638 * ((YD_sa / WH) - (TSLAG(YD_sa,1) / TSLAG(WH,1))) + 0.006116425188 * LOG(TSLAG(conf,1)) - 0.08518129149 * TSLAG(ect_BHWH,1) + 0.006642343108 * dummy_BH1

COMMENT> Household stock of securities
IDENTITY> Bh
EQ> Bh = BH_WH * WH

COMMENT> Securities transactions - HH
IDENTITY> Bh_tx
EQ> Bh_tx = Bh - TSLAG(Bh,1) - R_B_h

COMMENT> ================================================================
COMMENT> 12. HOUSING AND CREDIT
COMMENT> ================================================================

COMMENT> Real loan rate
IDENTITY> rL
EQ> rL = iL - pi_rate

COMMENT> Loan rate: error correction term (pass-through from the bond rate)
IDENTITY> ect_iL
EQ> ect_iL = iL - (0.01634074473 + 0.9324178057 * iB)

COMMENT> Loan rate - ECM
IDENTITY> iL
EQ> iL = TSLAG(iL,1) - 0.0001851843031 + 0.2779279426 * (TSLAG(iL,1) - TSLAG(iL,2)) + 0.6354998665 * (iNB - TSLAG(iNB,1)) - 0.09068298937 * TSLAG(ect_iL,1)

COMMENT> Real house price (s.a., log): error correction term
IDENTITY> ect_hp
EQ> ect_hp = LOG(hp) - (-11.81655152 + 1.283991238 * LOG(yd_sa))

COMMENT> Real house price (s.a., log) - ECM
IDENTITY> hp
EQ> LOG(hp) = LOG(TSLAG(hp,1)) - 0.00002379640596 + 0.6365018493 * (LOG(TSLAG(hp,1)) - LOG(TSLAG(hp,2))) - 0.6866624227 * (iL - TSLAG(iL,1)) + 0.06377817239 * (LOG(TSLAG(conf,1)) - LOG(TSLAG(conf,2))) + 0.01770247568 * dummy_hpboom - 0.02988861106 * TSLAG(ect_hp,1)

COMMENT> House price index (s.a.)
IDENTITY> House_sa
EQ> House_sa = hp * pc_sa

COMMENT> Real household investment (s.a., log) - growth equation
IDENTITY> ih_sa
EQ> LOG(ih_sa) = LOG(TSLAG(ih_sa,1)) - 0.005320249469 + 0.472328138 * (LOG(TSLAG(ih_sa,1)) - LOG(TSLAG(ih_sa,2))) + 0.585579514 * (LOG(House_sa / pinv) - LOG(TSLAG(House_sa,1) / TSLAG(pinv,1))) - 0.9531482627 * (rL - TSLAG(rL,1)) + 0.05693138306 * dummy_covid1 + 0.02008377388 * dummy_covid2

IDENTITY> ih
EQ> ih = ih_sa + ih_s

COMMENT> Nominal household investment
IDENTITY> Ih
EQ> Ih = ih * pinv

COMMENT> Household net borrowing / disposable income
IDENTITY> lh_tx_yd
EQ> lh_tx_yd = -0.1182930242 + 2.252058189 * (ih_sa * pinv / YD_sa) + 0.7007652899 * (LOG(hp) - LOG(TSLAG(hp,1))) - 6.017119464 * (iL - TSLAG(iL,1)) - 0.02372357635 * (-1 * TSLAG(Lh,1) / (4 * TSLAG(YD_sa,1)))

COMMENT> Household net borrowing
IDENTITY> Lh_tx
EQ> Lh_tx = -1 * lh_tx_yd * YD_sa

COMMENT> Household loan stock
IDENTITY> Lh
EQ> Lh = TSLAG(Lh,1) + Lh_tx + R_L_h

COMMENT> NFC net borrowing / last quarter's capital stock
IDENTITY> lnfc_tx_k
EQ> lnfc_tx_k = -0.08494981383 + 0.5886900803 * ik_sa + 1.091764001 * (ik_sa - TSLAG(ik_sa,1)) + 0.02118299187 * LOG(TSLAG(sentiment,1)) - 0.03859307807 * (-1 * TSLAG(Lnfc,1) / TSLAG(Knfc,1))

COMMENT> NFC net borrowing
IDENTITY> Lnfc_tx
EQ> Lnfc_tx = -1 * lnfc_tx_k * TSLAG(Knfc,1)

COMMENT> NFC loan stock
IDENTITY> Lnfc
EQ> Lnfc = TSLAG(Lnfc,1) + Lnfc_tx + R_L_nfc
END"

##### Step 2: I load the model #####
Model_exp=LOAD_MODEL(modelText = Model_exp.txt)

##### Step 3: I give values to the model variables ######

n <- nrow(data)

# Past values of the error-correction terms (ect_...) and of the errors of the confidence and
# expected-price equations (u_conf, u_ep). The short-run equations use their values in the
# previous quarters, so they are needed before the first simulated quarter. They are computed
# from the data with the same equations as in Step 1.
#
# WARNING: these lines repeat equations of Step 1. If you change one of them in Step 1 (a
# coefficient or a term), change it here too, otherwise the simulation starts from past values
# that don't match the model. If you add an error-correction equation, add its term here.

# Error correction term for real consumption
data$ect_c <- log(data$c_sa) - (5.270773868 + 0.4335372383 * log(data$yd_sa) + 0.09796138066 * log(data$wh) - 0.7734228265 * data$ur_sa + 0.06143212128 * log(data$conf))

# Error correction term for imports
data$ect_m <- log(data$m_sa) - (-16.09765938 + 2.184510619 * log(data$y_sa) + 1.242662241 * log(data$prod_gap_sa))

# Error correction term for investment rate
data$ect_ik <- data$ik_sa - (-0.117630347 + 0.01445812388 * data$ps_e_sa + 0.1022616264 * data$prod_gap_sa + 0.09176515098 * data$u_sa)

# Structural error of the confidence equation
data$u_conf <- log(data$conf) - (1.648483029 + 0.9196398568 * log(c(NA, data$conf[-n])) - 0.2482561579 * log(c(rep(NA, 2), data$conf[1:(n - 2)])) - 1.33834784 * data$pi - 0.0362413118 * log(data$VIX) - 0.128335638 * data$dummy_sent1 - 0.0327617908 * data$dummy_conf1 - 0.01843850958 * data$dummy_conf2 - 0.1340340545 * data$dummy_conf3)

# Structural error of the expected-prices equation
data$u_ep <- data$exp_pc - (2.867397404 + 0.8894813341 * c(NA, data$exp_pc[-n]) - 127.6077702 * data$pi + 190.5595037 * (data$pi - c(NA, data$pi[-n])) + 21.73473965 * (log(data$WTI) - log(c(NA, data$WTI[-n]))) + 126.0175706 * (c(NA, data$u_sa[-n]) - c(rep(NA, 2), data$u_sa[1:(n - 2)])) + 32.52487116 * data$dummy_ep1)

# Error correction term for employment
data$ect_L <- log(data$L_sa) - (8.577649844 + 0.6302590376 * log(data$yp_sa) - 0.129666456 * log(data$knfc))

# Error correction term for consumer prices
data$ect_pc <- log(data$pc_bp_sa) - (-0.2270925629 + 0.8341012871 * log(data$ULC_sa) + 0.04520053157 * log(data$WTI) + 0.1960340665 * log(data$E))

# Error correction term for wages
data$ect_w <- log(data$W_sa) - (log(data$pc_sa) + log(data$prod_sa) - 0.541259403 - 0.8010215175 * data$ur_sa)

# Error correction term for exports
data$ect_x <- log(data$x_sa) - (-1.853185199 + 1.467695753 * log(data$y_us))

# Error correction term for bond demand
data$ect_BHWH <- data$BH_WH - (-0.0218119523 + 0.5151695354 * data$iB - 0.1823192711 * data$i_us + 0.762465722 * (data$YD_sa / data$WH) - 0.0002364901302 * data$exp_pc)

# Loan rate: error correction term (pass-through from the bond rate)
data$ect_iL <- data$iL - (0.01634074473 + 0.9324178057 * data$iB)

# Real house price (s.a., log): error correction term
data$ect_hp <- log(data$hp) - (-11.81655152 + 1.283991238 * log(data$yd_sa))

# Data of every variable of the model (exogenous variables, and past values of the endogenous
# ones), by section of the model
Model_exp_Data=list(
  # --- Accounting identities ---
  Y              = TIMESERIES(data$GDP, START = c(1999, 1), FREQ = 4),
  C              = TIMESERIES(data$C, START = c(1999, 1), FREQ = 4),
  I              = TIMESERIES(data$I, START = c(1999, 1), FREQ = 4),
  CH_INV         = TIMESERIES(data$CH.INV, START = c(1999, 1), FREQ = 4),
  G              = TIMESERIES(data$G, START = c(1999, 1), FREQ = 4),
  X              = TIMESERIES(data$X, START = c(1999, 1), FREQ = 4),
  M              = TIMESERIES(data$M, START = c(1999, 1), FREQ = 4),
  Ih             = TIMESERIES(data$Ih, START = c(1999, 1), FREQ = 4),
  Infc           = TIMESERIES(data$Infc, START = c(1999, 1), FREQ = 4),
  Ifc            = TIMESERIES(data$Ifc, START = c(1999, 1), FREQ = 4),
  Ig             = TIMESERIES(data$Ig, START = c(1999, 1), FREQ = 4),
  YP             = TIMESERIES(data$YP, START = c(1999, 1), FREQ = 4),
  TP             = TIMESERIES(data$TP, START = c(1999, 1), FREQ = 4),
  tau_p          = TIMESERIES(data$tau_p, START = c(1999, 1), FREQ = 4),
  TY             = TIMESERIES(data$TY, START = c(1999, 1), FREQ = 4),
  tau_y          = TIMESERIES(data$tau_y, START = c(1999, 1), FREQ = 4),
  NIT            = TIMESERIES(data$NIT, START = c(1999, 1), FREQ = 4),
  WB             = TIMESERIES(data$WB, START = c(1999, 1), FREQ = 4),
  W              = TIMESERIES(data$W, START = c(1999, 1), FREQ = 4),
  L              = TIMESERIES(data$L, START = c(1999, 1), FREQ = 4),
  WBrw           = TIMESERIES(data$WBrw, START = c(1999, 1), FREQ = 4),
  omega_rw       = TIMESERIES(data$omega_rw, START = c(1999, 1), FREQ = 4),
  OS             = TIMESERIES(data$OS, START = c(1999, 1), FREQ = 4),
  GOS_h          = TIMESERIES(data$GOS_h, START = c(1999, 1), FREQ = 4),
  theta_h        = TIMESERIES(data$theta_h, START = c(1999, 1), FREQ = 4),
  MI_h           = TIMESERIES(data$MI_h, START = c(1999, 1), FREQ = 4),
  theta_mi       = TIMESERIES(data$theta_mi, START = c(1999, 1), FREQ = 4),
  GOS_fc         = TIMESERIES(data$GOS_fc, START = c(1999, 1), FREQ = 4),
  theta_fc       = TIMESERIES(data$theta_fc, START = c(1999, 1), FREQ = 4),
  GOS_g          = TIMESERIES(data$GOS_g, START = c(1999, 1), FREQ = 4),
  theta_g        = TIMESERIES(data$theta_g, START = c(1999, 1), FREQ = 4),
  GOS_nfc        = TIMESERIES(data$GOS_nfc, START = c(1999, 1), FREQ = 4),
  INTh           = TIMESERIES(data$INTh, START = c(1999, 1), FREQ = 4),
  iL_eff         = TIMESERIES(data$iL_eff, START = c(1999, 1), FREQ = 4),
  Lh             = TIMESERIES(data$Lh, START = c(1999, 1), FREQ = 4),
  iB_eff         = TIMESERIES(data$iB_eff, START = c(1999, 1), FREQ = 4),
  Bh             = TIMESERIES(data$Bh, START = c(1999, 1), FREQ = 4),
  INTnfc         = TIMESERIES(data$INTnfc, START = c(1999, 1), FREQ = 4),
  Lnfc           = TIMESERIES(data$Lnfc, START = c(1999, 1), FREQ = 4),
  Bnfc           = TIMESERIES(data$Bnfc, START = c(1999, 1), FREQ = 4),
  INTfc          = TIMESERIES(data$INTfc, START = c(1999, 1), FREQ = 4),
  Lfc            = TIMESERIES(data$Lfc, START = c(1999, 1), FREQ = 4),
  Bfc            = TIMESERIES(data$Bfc, START = c(1999, 1), FREQ = 4),
  INTg           = TIMESERIES(data$INTg, START = c(1999, 1), FREQ = 4),
  Lg             = TIMESERIES(data$Lg, START = c(1999, 1), FREQ = 4),
  Bg             = TIMESERIES(data$Bg, START = c(1999, 1), FREQ = 4),
  INTrw          = TIMESERIES(data$INTrw, START = c(1999, 1), FREQ = 4),
  Lrw            = TIMESERIES(data$Lrw, START = c(1999, 1), FREQ = 4),
  Brw            = TIMESERIES(data$Brw, START = c(1999, 1), FREQ = 4),
  Th             = TIMESERIES(data$Th, START = c(1999, 1), FREQ = 4),
  tau_h          = TIMESERIES(data$tau_h, START = c(1999, 1), FREQ = 4),
  Ph             = TIMESERIES(data$Ph, START = c(1999, 1), FREQ = 4),
  tau_int        = TIMESERIES(data$tau_int, START = c(1999, 1), FREQ = 4),
  Tnfc           = TIMESERIES(data$Tnfc, START = c(1999, 1), FREQ = 4),
  tau_nfc        = TIMESERIES(data$tau_nfc, START = c(1999, 1), FREQ = 4),
  Tfc            = TIMESERIES(data$Tfc, START = c(1999, 1), FREQ = 4),
  tau_fc         = TIMESERIES(data$tau_fc, START = c(1999, 1), FREQ = 4),
  Tg             = TIMESERIES(data$Tg, START = c(1999, 1), FREQ = 4),
  OTg            = TIMESERIES(data$OTg, START = c(1999, 1), FREQ = 4),
  OTh            = TIMESERIES(data$OTh, START = c(1999, 1), FREQ = 4),
  OTnfc          = TIMESERIES(data$OTnfc, START = c(1999, 1), FREQ = 4),
  OTfc           = TIMESERIES(data$OTfc, START = c(1999, 1), FREQ = 4),
  OTrw           = TIMESERIES(data$OTrw, START = c(1999, 1), FREQ = 4),
  YD             = TIMESERIES(data$YD, START = c(1999, 1), FREQ = 4),
  NLh            = TIMESERIES(data$NLh, START = c(1999, 1), FREQ = 4),
  NLnfc          = TIMESERIES(data$NLnfc, START = c(1999, 1), FREQ = 4),
  Pnfc           = TIMESERIES(data$Pnfc, START = c(1999, 1), FREQ = 4),
  NLfc           = TIMESERIES(data$NLfc, START = c(1999, 1), FREQ = 4),
  Pfc            = TIMESERIES(data$Pfc, START = c(1999, 1), FREQ = 4),
  NLg            = TIMESERIES(data$NLg, START = c(1999, 1), FREQ = 4),
  Pg             = TIMESERIES(data$Pg, START = c(1999, 1), FREQ = 4),
  NLrw           = TIMESERIES(data$NLrw, START = c(1999, 1), FREQ = 4),
  Prw            = TIMESERIES(data$Prw, START = c(1999, 1), FREQ = 4),

  # --- Financial transactions ---
  Oh_tx          = TIMESERIES(data$Oh_tx, START = c(1999, 1), FREQ = 4),
  Eh_tx          = TIMESERIES(data$Eh_tx, START = c(1999, 1), FREQ = 4),
  Bh_tx          = TIMESERIES(data$Bh_tx, START = c(1999, 1), FREQ = 4),
  Lh_tx          = TIMESERIES(data$Lh_tx, START = c(1999, 1), FREQ = 4),
  Onfc_tx        = TIMESERIES(data$Onfc_tx, START = c(1999, 1), FREQ = 4),
  Enfc_tx        = TIMESERIES(data$Enfc_tx, START = c(1999, 1), FREQ = 4),
  Bnfc_tx        = TIMESERIES(data$Bnfc_tx, START = c(1999, 1), FREQ = 4),
  Lnfc_tx        = TIMESERIES(data$Lnfc_tx, START = c(1999, 1), FREQ = 4),
  Lfc_tx         = TIMESERIES(data$Lfc_tx, START = c(1999, 1), FREQ = 4),
  Lg_tx          = TIMESERIES(data$Lg_tx, START = c(1999, 1), FREQ = 4),
  Lrw_tx         = TIMESERIES(data$Lrw_tx, START = c(1999, 1), FREQ = 4),
  Bg_tx          = TIMESERIES(data$Bg_tx, START = c(1999, 1), FREQ = 4),
  Eg_tx          = TIMESERIES(data$Eg_tx, START = c(1999, 1), FREQ = 4),
  Og_tx          = TIMESERIES(data$Og_tx, START = c(1999, 1), FREQ = 4),
  Bfc_tx         = TIMESERIES(data$Bfc_tx, START = c(1999, 1), FREQ = 4),
  Brw_tx         = TIMESERIES(data$Brw_tx, START = c(1999, 1), FREQ = 4),
  Ofc_tx         = TIMESERIES(data$Ofc_tx, START = c(1999, 1), FREQ = 4),
  Orw_tx         = TIMESERIES(data$Orw_tx, START = c(1999, 1), FREQ = 4),
  Erw_tx         = TIMESERIES(data$Erw_tx, START = c(1999, 1), FREQ = 4),
  Efc_tx         = TIMESERIES(data$Efc_tx, START = c(1999, 1), FREQ = 4),
  redundant      = TIMESERIES(rep(0, nrow(data)), START = c(1999, 1), FREQ = 4),

  # --- Stock accumulation - financial ---
  Oh             = TIMESERIES(data$Oh, START = c(1999, 1), FREQ = 4),
  R_O_h          = TIMESERIES(data$R_O_h, START = c(1999, 1), FREQ = 4),
  Ofc            = TIMESERIES(data$Ofc, START = c(1999, 1), FREQ = 4),
  R_O_fc         = TIMESERIES(data$R_O_fc, START = c(1999, 1), FREQ = 4),
  R_L_fc         = TIMESERIES(data$R_L_fc, START = c(1999, 1), FREQ = 4),
  Enfc           = TIMESERIES(data$Enfc, START = c(1999, 1), FREQ = 4),
  R_E_nfc        = TIMESERIES(data$R_E_nfc, START = c(1999, 1), FREQ = 4),
  R_B_g          = TIMESERIES(data$R_B_g, START = c(1999, 1), FREQ = 4),
  R_B_fc         = TIMESERIES(data$R_B_fc, START = c(1999, 1), FREQ = 4),
  Onfc           = TIMESERIES(data$Onfc, START = c(1999, 1), FREQ = 4),
  R_O_nfc        = TIMESERIES(data$R_O_nfc, START = c(1999, 1), FREQ = 4),
  Orw            = TIMESERIES(data$Orw, START = c(1999, 1), FREQ = 4),
  R_O_rw         = TIMESERIES(data$R_O_rw, START = c(1999, 1), FREQ = 4),
  Eh             = TIMESERIES(data$Eh, START = c(1999, 1), FREQ = 4),
  R_E_h          = TIMESERIES(data$R_E_h, START = c(1999, 1), FREQ = 4),
  R_B_nfc        = TIMESERIES(data$R_B_nfc, START = c(1999, 1), FREQ = 4),
  Efc            = TIMESERIES(data$Efc, START = c(1999, 1), FREQ = 4),
  R_E_fc         = TIMESERIES(data$R_E_fc, START = c(1999, 1), FREQ = 4),
  R_L_g          = TIMESERIES(data$R_L_g, START = c(1999, 1), FREQ = 4),
  Eg             = TIMESERIES(data$Eg, START = c(1999, 1), FREQ = 4),
  R_E_g          = TIMESERIES(data$R_E_g, START = c(1999, 1), FREQ = 4),
  Og             = TIMESERIES(data$Og, START = c(1999, 1), FREQ = 4),
  R_O_g          = TIMESERIES(data$R_O_g, START = c(1999, 1), FREQ = 4),
  R_L_rw         = TIMESERIES(data$R_L_rw, START = c(1999, 1), FREQ = 4),
  Erw            = TIMESERIES(data$Erw, START = c(1999, 1), FREQ = 4),
  R_E_rw         = TIMESERIES(data$R_E_rw, START = c(1999, 1), FREQ = 4),
  R_B_rw         = TIMESERIES(data$R_B_rw, START = c(1999, 1), FREQ = 4),

  # --- 1. Consumption equation ---
  WH             = TIMESERIES(data$WH, START = c(1999, 1), FREQ = 4),
  wh             = TIMESERIES(data$wh, START = c(1999, 1), FREQ = 4),
  pc             = TIMESERIES(data$pc, START = c(1999, 1), FREQ = 4),
  iB             = TIMESERIES(c(rep(data$iB[1], 20), data$iB), START = c(1994, 1), FREQ = 4),   # extended back 20 quarters for iB_eff
  iL             = TIMESERIES(c(rep(data$iL[1], 8), data$iL), START = c(1997, 1), FREQ = 4),   # extended back 8 quarters for iL_eff
  rB             = TIMESERIES(data$rB, START = c(1999, 1), FREQ = 4),
  pi_rate        = TIMESERIES(data$pi, START = c(1999, 1), FREQ = 4),   # annual inflation (pi in the data)
  yd             = TIMESERIES(data$yd, START = c(1999, 1), FREQ = 4),
  yd_sa          = TIMESERIES(data$yd_sa, START = c(1999, 1), FREQ = 4),
  yd_s           = TIMESERIES(data$yd_s, START = c(1999, 1), FREQ = 4),
  ect_c          = TIMESERIES(data$ect_c, START = c(1999, 1), FREQ = 4),
  c_sa           = TIMESERIES(data$c_sa, START = c(1999, 1), FREQ = 4),
  ur_sa          = TIMESERIES(data$ur_sa, START = c(1999, 1), FREQ = 4),
  conf           = TIMESERIES(data$conf, START = c(1999, 1), FREQ = 4),
  exp_pc         = TIMESERIES(data$exp_pc, START = c(1999, 1), FREQ = 4),
  c              = TIMESERIES(data$c, START = c(1999, 1), FREQ = 4),
  c_s            = TIMESERIES(data$c_s, START = c(1999, 1), FREQ = 4),

  # --- 2. Import equation ---
  y              = TIMESERIES(data$y, START = c(1999, 1), FREQ = 4),
  i              = TIMESERIES(data$i, START = c(1999, 1), FREQ = 4),
  ch_inv         = TIMESERIES(data$ch.inv, START = c(1999, 1), FREQ = 4),
  g              = TIMESERIES(data$g, START = c(1999, 1), FREQ = 4),
  x              = TIMESERIES(data$x, START = c(1999, 1), FREQ = 4),
  m              = TIMESERIES(data$m, START = c(1999, 1), FREQ = 4),
  y_sa           = TIMESERIES(data$y_sa, START = c(1999, 1), FREQ = 4),
  y_s            = TIMESERIES(data$y_s, START = c(1999, 1), FREQ = 4),
  ect_m          = TIMESERIES(data$ect_m, START = c(1999, 1), FREQ = 4),
  m_sa           = TIMESERIES(data$m_sa, START = c(1999, 1), FREQ = 4),
  prod_gap_sa    = TIMESERIES(data$prod_gap_sa, START = c(1999, 1), FREQ = 4),
  dummy_m09      = TIMESERIES(data$dummy_m09, START = c(1999, 1), FREQ = 4),
  m_s            = TIMESERIES(data$m_s, START = c(1999, 1), FREQ = 4),
  pm             = TIMESERIES(data$pm, START = c(1999, 1), FREQ = 4),

  # --- 3. Investment rate equation ---
  ps             = TIMESERIES(data$ps, START = c(1999, 1), FREQ = 4),
  ps_sa          = TIMESERIES(data$ps_sa, START = c(1999, 1), FREQ = 4),
  ps_s           = TIMESERIES(data$ps_s, START = c(1999, 1), FREQ = 4),
  ps_e_sa        = TIMESERIES(data$ps_e_sa, START = c(1999, 1), FREQ = 4),
  sentiment      = TIMESERIES(data$sentiment, START = c(1999, 1), FREQ = 4),
  u              = TIMESERIES(data$u, START = c(1999, 1), FREQ = 4),
  yp             = TIMESERIES(data$yp, START = c(1999, 1), FREQ = 4),
  knfc           = TIMESERIES(data$knfc, START = c(1999, 1), FREQ = 4),
  u_sa           = TIMESERIES(data$u_sa, START = c(1999, 1), FREQ = 4),
  u_s            = TIMESERIES(data$u_s, START = c(1999, 1), FREQ = 4),
  Knfc           = TIMESERIES(data$Knfc_quarterly, START = c(1999, 1), FREQ = 4),
  pinv           = TIMESERIES(data$pinv, START = c(1999, 1), FREQ = 4),
  DEPnfc         = TIMESERIES(data$DEPnfc, START = c(1999, 1), FREQ = 4),
  OCKnfc         = TIMESERIES(data$OTKnfc, START = c(1999, 1), FREQ = 4),
  dep_rate_nfc   = TIMESERIES(data$dep_rate_nfc, START = c(1999, 1), FREQ = 4),
  other_rate_nfc = TIMESERIES(data$other_rate_nfc, START = c(1999, 1), FREQ = 4),
  infc           = TIMESERIES(data$infc, START = c(1999, 1), FREQ = 4),
  ik             = TIMESERIES(data$ik, START = c(1999, 1), FREQ = 4),
  ect_ik         = TIMESERIES(data$ect_ik, START = c(1999, 1), FREQ = 4),
  ik_sa          = TIMESERIES(data$ik_sa, START = c(1999, 1), FREQ = 4),
  VIX            = TIMESERIES(data$VIX, START = c(1999, 1), FREQ = 4),
  ik_s           = TIMESERIES(data$ik_s, START = c(1999, 1), FREQ = 4),

  # --- 4. Production equation ---
  yp_sa          = TIMESERIES(data$yp_sa, START = c(1999, 1), FREQ = 4),
  sb_sa          = TIMESERIES(data$sb_sa, START = c(1999, 1), FREQ = 4),
  ch_inv_sa      = TIMESERIES(data$ch_inv_sa, START = c(1999, 1), FREQ = 4),
  dummy_yp2      = TIMESERIES(data$dummy_yp2, START = c(1999, 1), FREQ = 4),
  dummy_covid1   = TIMESERIES(data$dummy_covid1, START = c(1999, 1), FREQ = 4),
  dummy_covid2   = TIMESERIES(data$dummy_covid2, START = c(1999, 1), FREQ = 4),
  yp_s           = TIMESERIES(data$yp_s, START = c(1999, 1), FREQ = 4),
  py             = TIMESERIES(data$py, START = c(1999, 1), FREQ = 4),
  s              = TIMESERIES(data$s, START = c(1999, 1), FREQ = 4),
  s_sa           = TIMESERIES(data$s_sa, START = c(1999, 1), FREQ = 4),
  s_s            = TIMESERIES(data$s_s, START = c(1999, 1), FREQ = 4),
  sb             = TIMESERIES(data$sb, START = c(1999, 1), FREQ = 4),
  tp             = TIMESERIES(data$tp, START = c(1999, 1), FREQ = 4),
  disc           = TIMESERIES(data$disc, START = c(1999, 1), FREQ = 4),
  sb_s           = TIMESERIES(data$sb_s, START = c(1999, 1), FREQ = 4),
  ch_inv_s       = TIMESERIES(data$ch_inv_s, START = c(1999, 1), FREQ = 4),
  prod           = TIMESERIES(data$prod, START = c(1999, 1), FREQ = 4),
  LF_sa          = TIMESERIES(data$LF_sa, START = c(1999, 1), FREQ = 4),
  L_sa           = TIMESERIES(data$L_sa, START = c(1999, 1), FREQ = 4),
  LF             = TIMESERIES(data$LF, START = c(1999, 1), FREQ = 4),
  LF_s           = TIMESERIES(data$LF_s, START = c(1999, 1), FREQ = 4),
  ur             = TIMESERIES(data$ur, START = c(1999, 1), FREQ = 4),
  ur_s           = TIMESERIES(data$ur_s, START = c(1999, 1), FREQ = 4),

  # --- 5. Expectation indicators ---
  dummy_sent1    = TIMESERIES(data$dummy_sent1, START = c(1999, 1), FREQ = 4),
  dummy_sent2    = TIMESERIES(data$dummy_sent2, START = c(1999, 1), FREQ = 4),
  dummy_conf1    = TIMESERIES(data$dummy_conf1, START = c(1999, 1), FREQ = 4),
  dummy_conf2    = TIMESERIES(data$dummy_conf2, START = c(1999, 1), FREQ = 4),
  dummy_conf3    = TIMESERIES(data$dummy_conf3, START = c(1999, 1), FREQ = 4),
  u_conf         = TIMESERIES(data$u_conf, START = c(1999, 1), FREQ = 4),
  WTI            = TIMESERIES(data$WTI, START = c(1999, 1), FREQ = 4),
  dummy_ep1      = TIMESERIES(data$dummy_ep1, START = c(1999, 1), FREQ = 4),
  u_ep           = TIMESERIES(data$u_ep, START = c(1999, 1), FREQ = 4),

  # --- 6. Employment equation ---
  ect_L          = TIMESERIES(data$ect_L, START = c(1999, 1), FREQ = 4),
  dummy_prod1    = TIMESERIES(data$dummy_prod1, START = c(1999, 1), FREQ = 4),
  prod_sa        = TIMESERIES(data$prod_sa, START = c(1999, 1), FREQ = 4),
  prod_s         = TIMESERIES(data$prod_s, START = c(1999, 1), FREQ = 4),
  prod_gap       = TIMESERIES(data$prod_gap, START = c(1999, 1), FREQ = 4),
  prod_us        = TIMESERIES(data$prod_us, START = c(1999, 1), FREQ = 4),
  prod_gap_s     = TIMESERIES(data$prod_gap_s, START = c(1999, 1), FREQ = 4),

  # --- 7. Inventories ---
  ptp            = TIMESERIES(data$ptp, START = c(1999, 1), FREQ = 4),

  # --- 8. Consumer prices equation ---
  pc_bp          = TIMESERIES(data$pc_bp, START = c(1999, 1), FREQ = 4),
  pc_bp_sa       = TIMESERIES(data$pc_bp_sa, START = c(1999, 1), FREQ = 4),
  pc_bp_s        = TIMESERIES(data$pc_bp_s, START = c(1999, 1), FREQ = 4),
  ULC            = TIMESERIES(data$ULC, START = c(1999, 1), FREQ = 4),
  ULC_sa         = TIMESERIES(data$ULC_sa, START = c(1999, 1), FREQ = 4),
  ULC_s          = TIMESERIES(data$ULC_s, START = c(1999, 1), FREQ = 4),
  pc_sa          = TIMESERIES(data$pc_sa, START = c(1999, 1), FREQ = 4),
  pc_s           = TIMESERIES(data$pc_s, START = c(1999, 1), FREQ = 4),
  ect_pc         = TIMESERIES(data$ect_pc, START = c(1999, 1), FREQ = 4),
  E              = TIMESERIES(data$E, START = c(1999, 1), FREQ = 4),
  mu_pinv        = TIMESERIES(data$mu_pinv, START = c(1999, 1), FREQ = 4),
  mu_pm          = TIMESERIES(data$mu_pm, START = c(1999, 1), FREQ = 4),
  mu_py          = TIMESERIES(data$mu_py, START = c(1999, 1), FREQ = 4),
  mu_ptp         = TIMESERIES(data$mu_ptp, START = c(1999, 1), FREQ = 4),
  px             = TIMESERIES(data$px, START = c(1999, 1), FREQ = 4),
  mu_px          = TIMESERIES(data$mu_px, START = c(1999, 1), FREQ = 4),
  pgov           = TIMESERIES(data$pgov, START = c(1999, 1), FREQ = 4),
  mu_pgov        = TIMESERIES(data$mu_pgov, START = c(1999, 1), FREQ = 4),

  # --- 9. Wages equation ---
  ect_w          = TIMESERIES(data$ect_w, START = c(1999, 1), FREQ = 4),
  W_sa           = TIMESERIES(data$W_sa, START = c(1999, 1), FREQ = 4),
  dummy_w1       = TIMESERIES(data$dummy_w1, START = c(1999, 1), FREQ = 4),
  dummy_w2       = TIMESERIES(data$dummy_w2, START = c(1999, 1), FREQ = 4),
  dummy_w3       = TIMESERIES(data$dummy_w3, START = c(1999, 1), FREQ = 4),
  W_s            = TIMESERIES(data$W_s, START = c(1999, 1), FREQ = 4),

  # --- 10. Export equation ---
  ect_x          = TIMESERIES(data$ect_x, START = c(1999, 1), FREQ = 4),
  x_sa           = TIMESERIES(data$x_sa, START = c(1999, 1), FREQ = 4),
  y_us           = TIMESERIES(data$y_us, START = c(1999, 1), FREQ = 4),
  x_s            = TIMESERIES(data$x_s, START = c(1999, 1), FREQ = 4),

  # --- 11. Household bond demand equation ---
  YD_sa          = TIMESERIES(data$YD_sa, START = c(1999, 1), FREQ = 4),
  ect_BHWH       = TIMESERIES(data$ect_BHWH, START = c(1999, 1), FREQ = 4),
  BH_WH          = TIMESERIES(data$BH_WH, START = c(1999, 1), FREQ = 4),
  i_us           = TIMESERIES(data$i_us, START = c(1999, 1), FREQ = 4),
  dummy_BH1      = TIMESERIES(data$dummy_BH1, START = c(1999, 1), FREQ = 4),
  R_B_h          = TIMESERIES(data$R_B_h, START = c(1999, 1), FREQ = 4),

  # --- 12. Housing and credit ---
  rL             = TIMESERIES(data$rL, START = c(1999, 1), FREQ = 4),
  ect_iL         = TIMESERIES(data$ect_iL, START = c(1999, 1), FREQ = 4),
  iNB            = TIMESERIES(data$iNB, START = c(1999, 1), FREQ = 4),   # discount rate of Danmarks Nationalbank
  ect_hp         = TIMESERIES(data$ect_hp, START = c(1999, 1), FREQ = 4),
  hp             = TIMESERIES(data$hp, START = c(1999, 1), FREQ = 4),
  dummy_hpboom   = TIMESERIES(data$dummy_hpboom, START = c(1999, 1), FREQ = 4),
  House_sa       = TIMESERIES(data$House_sa, START = c(1999, 1), FREQ = 4),
  ih_sa          = TIMESERIES(data$ih_sa, START = c(1999, 1), FREQ = 4),
  ih             = TIMESERIES(data$ih, START = c(1999, 1), FREQ = 4),
  ih_s           = TIMESERIES(data$ih_s, START = c(1999, 1), FREQ = 4),
  lh_tx_yd       = TIMESERIES(data$lh_tx_yd, START = c(1999, 1), FREQ = 4),
  R_L_h          = TIMESERIES(data$R_L_h, START = c(1999, 1), FREQ = 4),
  lnfc_tx_k      = TIMESERIES(data$lnfc_tx_k, START = c(1999, 1), FREQ = 4),
  R_L_nfc        = TIMESERIES(data$R_L_nfc, START = c(1999, 1), FREQ = 4)
  )

##### Step 4: I load the data into the model ######
Model_exp=LOAD_MODEL_DATA(Model_exp,Model_exp_Data)

##### Step 5: I run the model #####

# 2001Q1 is the first quarter for which all the lags the model needs are in the data
Model_exp_Baseline <- SIMULATE(Model_exp,
                        simType='DYNAMIC',
                        TSRANGE=c(2001,1,2026,2),
                        simConvergence=0.00001,
                        simIterLimit=10000)

##### Step 6: I check the consistency of the generated baseline ######

# Redundant equation: the budget constraint of the financial corporations, implied by all the
# others, must hold in every quarter (zero up to rounding; the scale of the plot is -1 to 1)
print(Model_exp_Baseline$simulation$redundant)
plot(Model_exp_Baseline$simulation$redundant, type = "l", col = "blue", xlab = "", ylab = "", main = "Redundant equation", ylim = c(-1, 1))
abline(h = 0, lty = 2)

# Horizontal consistency: the net lending of all the sectors sums to zero
total_NL <- Model_exp_Baseline$simulation$NLh + Model_exp_Baseline$simulation$NLnfc + Model_exp_Baseline$simulation$NLfc +
  Model_exp_Baseline$simulation$NLg + Model_exp_Baseline$simulation$NLrw
plot(total_NL, type = "l", col = "red", lwd = 2, xlab = "", ylab = "", main = "Sum of net lending of all sectors", ylim = c(-1, 1))
abline(h = 0, lty = 2)

# Real GDP (seasonally adjusted): simulation against the data
y_data <- window(TIMESERIES(data$y_sa, START = c(1999, 1), FREQ = 4), start = c(2001, 1))
y_sim  <- Model_exp_Baseline$simulation$y_sa
plot(y_data, type = "l", lwd = 2, xlab = "", ylab = "", main = "Real GDP (s.a.)", ylim = range(y_data, y_sim, na.rm = TRUE))
lines(y_sim, col = "red", lwd = 2)
legend("topleft", legend = c("Data", "Simulation"), col = c("black", "red"), lwd = 2, bty = "n")
