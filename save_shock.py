# -*- coding: utf-8 -*-
"""
Created on Wed Jun 21 17:57:27 2023

@author: Leo
"""

import pandas as pd
import os
from astropy.io import fits
import pymysql
import numpy as np
import pyneb as pn
from tabulate import tabulate

#%%

db = pymysql.connect(host=os.environ['MdB_HOST'], db=os.environ['MdB_DBs'], user=os.environ['MdB_USER'], passwd=os.environ['MdB_PASSWD'], port = int(os.environ['MDB_PORT']))

n100 = pd.read_sql("""SELECT shock_params.shck_vel AS shck_vel, 
                         shock_params.mag_fld AS mag_fld,
                         emis_VI.HI_6563 AS Ha,
                         emis_VI.HI_4861 AS Hb,
                         emis_VI.NII_6583 AS N2,
                         emis_VI.NII_5755 AS NT2,
                         emis_VI.OI_6300 AS O1,
                         (emis_VI.OII_3727+emis_VI.OII_3729) AS O2,
                         (emis_VI.OII_7320+emis_VI.OII_7330) AS OT2,
                         emis_VI.OIII_5007 AS O3,
                         emis_VI.OIII_4363 AS OT3,
                         (emis_VI.SII_6716+emis_VI.SII_6731) AS S2,
                         (emis_VI.SII_4069+emis_VI.SII_4076) AS ST2,
                         emis_VI.SII_6716 AS S2A,
                         emis_VI.SII_6731 AS S2B,
                         emis_VI.CaII_7291 AS Ca2A,
                         emis_VI.CaII_7324 AS Ca2B,
                         abundances.name AS Metal
                         FROM shock_params
                         INNER JOIN emis_VI ON emis_VI.ModelID=shock_params.ModelID
                         INNER JOIN abundances ON abundances.AbundID=shock_params.AbundID
                         WHERE shock_params.preshck_dens=100
                         AND emis_VI.model_type='shock'
                         AND shock_params.ref='Allen08'
                         ORDER BY shck_vel, mag_fld;
                         """, con=db)

n10 = pd.read_sql("""SELECT shock_params.shck_vel AS shck_vel, 
                         shock_params.mag_fld AS mag_fld,
                         emis_VI.HI_6563 AS Ha,
                         emis_VI.HI_4861 AS Hb,
                         emis_VI.NII_6583 AS N2,
                         emis_VI.NII_5755 AS NT2,
                         emis_VI.OI_6300 AS O1,
                         (emis_VI.OII_3727+emis_VI.OII_3729) AS O2,
                         (emis_VI.OII_7320+emis_VI.OII_7330) AS OT2,
                         emis_VI.OIII_5007 AS O3,
                         emis_VI.OIII_4363 AS OT3,
                         (emis_VI.SII_6716+emis_VI.SII_6731) AS S2,
                         (emis_VI.SII_4069+emis_VI.SII_4076) AS ST2,
                         emis_VI.SII_6716 AS S2A,
                         emis_VI.SII_6731 AS S2B,
                         emis_VI.CaII_7291 AS Ca2A,
                         emis_VI.CaII_7324 AS Ca2B,
                         abundances.name AS Metal
                         FROM shock_params
                         INNER JOIN emis_VI ON emis_VI.ModelID=shock_params.ModelID
                         INNER JOIN abundances ON abundances.AbundID=shock_params.AbundID
                         WHERE shock_params.preshck_dens=10
                         AND abundances.name='Allen2008_Solar'
                         AND emis_VI.model_type='shock'
                         AND shock_params.ref='Allen08'
                         ORDER BY shck_vel, mag_fld;
                         """, con=db)
                         
n1ts = pd.read_sql("""SELECT shock_params.shck_vel AS shck_vel, 
                         shock_params.mag_fld AS mag_fld,
                         emis_VI.HI_6563 AS Ha,
                         emis_VI.HI_4861 AS Hb,
                         emis_VI.NII_6583 AS N2,
                         emis_VI.NII_5755 AS NT2,
                         emis_VI.OI_6300 AS O1,
                         (emis_VI.OII_3727+emis_VI.OII_3729) AS O2,
                         (emis_VI.OII_7320+emis_VI.OII_7330) AS OT2,
                         emis_VI.OIII_5007 AS O3,
                         emis_VI.OIII_4363 AS OT3,
                         (emis_VI.SII_6716+emis_VI.SII_6731) AS S2,
                         (emis_VI.SII_4069+emis_VI.SII_4076) AS ST2,
                         emis_VI.SII_6716 AS S2A,
                         emis_VI.SII_6731 AS S2B,
                         emis_VI.CaII_7291 AS Ca2A,
                         emis_VI.CaII_7324 AS Ca2B,
                         abundances.name AS Metal
                         FROM shock_params
                         INNER JOIN emis_VI ON emis_VI.ModelID=shock_params.ModelID
                         INNER JOIN abundances ON abundances.AbundID=shock_params.AbundID
                         WHERE shock_params.preshck_dens=1
                         AND abundances.name='Allen2008_TwiceSolar'
                         AND emis_VI.model_type='shock'
                         AND shock_params.ref='Allen08'
                         ORDER BY shck_vel, mag_fld;
                         """, con=db)

n1s = pd.read_sql("""SELECT shock_params.shck_vel AS shck_vel, 
                         shock_params.mag_fld AS mag_fld,
                         emis_VI.HI_6563 AS Ha,
                         emis_VI.HI_4861 AS Hb,
                         emis_VI.NII_6583 AS N2,
                         emis_VI.NII_5755 AS NT2,
                         emis_VI.OI_6300 AS O1,
                         (emis_VI.OII_3727+emis_VI.OII_3729) AS O2,
                         (emis_VI.OII_7320+emis_VI.OII_7330) AS OT2,
                         emis_VI.OIII_5007 AS O3,
                         emis_VI.OIII_4363 AS OT3,
                         (emis_VI.SII_6716+emis_VI.SII_6731) AS S2,
                         (emis_VI.SII_4069+emis_VI.SII_4076) AS ST2,
                         emis_VI.SII_6716 AS S2A,
                         emis_VI.SII_6731 AS S2B,
                         emis_VI.CaII_7291 AS Ca2A,
                         emis_VI.CaII_7324 AS Ca2B,
                         abundances.name AS Metal
                         FROM shock_params
                         INNER JOIN emis_VI ON emis_VI.ModelID=shock_params.ModelID
                         INNER JOIN abundances ON abundances.AbundID=shock_params.AbundID
                         WHERE shock_params.preshck_dens=1
                         AND abundances.name='Allen2008_Solar'
                         AND emis_VI.model_type='shock'
                         AND shock_params.ref='Allen08'
                         ORDER BY shck_vel, mag_fld;
                         """, con=db)

n1dop = pd.read_sql("""SELECT shock_params.shck_vel AS shck_vel, 
                         shock_params.mag_fld AS mag_fld,
                         emis_VI.HI_6563 AS Ha,
                         emis_VI.HI_4861 AS Hb,
                         emis_VI.NII_6583 AS N2,
                         emis_VI.NII_5755 AS NT2,
                         emis_VI.OI_6300 AS O1,
                         (emis_VI.OII_3727+emis_VI.OII_3729) AS O2,
                         (emis_VI.OII_7320+emis_VI.OII_7330) AS OT2,
                         emis_VI.OIII_5007 AS O3,
                         emis_VI.OIII_4363 AS OT3,
                         (emis_VI.SII_6716+emis_VI.SII_6731) AS S2,
                         (emis_VI.SII_4069+emis_VI.SII_4076) AS ST2,
                         emis_VI.SII_6716 AS S2A,
                         emis_VI.SII_6731 AS S2B,
                         emis_VI.CaII_7291 AS Ca2A,
                         emis_VI.CaII_7324 AS Ca2B,
                         abundances.name AS Metal
                         FROM shock_params
                         INNER JOIN emis_VI ON emis_VI.ModelID=shock_params.ModelID
                         INNER JOIN abundances ON abundances.AbundID=shock_params.AbundID
                         WHERE shock_params.preshck_dens=1
                         AND abundances.name='Allen2008_Dopita2005'
                         AND emis_VI.model_type='shock'
                         AND shock_params.ref='Allen08'
                         ORDER BY shck_vel, mag_fld;
                         """, con=db)

n1lmc = pd.read_sql("""SELECT shock_params.shck_vel AS shck_vel, 
                         shock_params.mag_fld AS mag_fld,
                         emis_VI.HI_6563 AS Ha,
                         emis_VI.HI_4861 AS Hb,
                         emis_VI.NII_6583 AS N2,
                         emis_VI.NII_5755 AS NT2,
                         emis_VI.OI_6300 AS O1,
                         (emis_VI.OII_3727+emis_VI.OII_3729) AS O2,
                         (emis_VI.OII_7320+emis_VI.OII_7330) AS OT2,
                         emis_VI.OIII_5007 AS O3,
                         emis_VI.OIII_4363 AS OT3,
                         (emis_VI.SII_6716+emis_VI.SII_6731) AS S2,
                         (emis_VI.SII_4069+emis_VI.SII_4076) AS ST2,
                         emis_VI.SII_6716 AS S2A,
                         emis_VI.SII_6731 AS S2B,
                         emis_VI.CaII_7291 AS Ca2A,
                         emis_VI.CaII_7324 AS Ca2B,
                         abundances.name AS Metal
                         FROM shock_params
                         INNER JOIN emis_VI ON emis_VI.ModelID=shock_params.ModelID
                         INNER JOIN abundances ON abundances.AbundID=shock_params.AbundID
                         WHERE shock_params.preshck_dens=1
                         AND abundances.name='Allen2008_LMC'
                         AND emis_VI.model_type='shock'
                         AND shock_params.ref='Allen08'
                         ORDER BY shck_vel, mag_fld;
                         """, con=db)
                         
n1smc = pd.read_sql("""SELECT shock_params.shck_vel AS shck_vel, 
                         shock_params.mag_fld AS mag_fld,
                         emis_VI.HI_6563 AS Ha,
                         emis_VI.HI_4861 AS Hb,
                         emis_VI.NII_6583 AS N2,
                         emis_VI.NII_5755 AS NT2,
                         emis_VI.OI_6300 AS O1,
                         (emis_VI.OII_3727+emis_VI.OII_3729) AS O2,
                         (emis_VI.OII_7320+emis_VI.OII_7330) AS OT2,
                         emis_VI.OIII_5007 AS O3,
                         emis_VI.OIII_4363 AS OT3,
                         (emis_VI.SII_6716+emis_VI.SII_6731) AS S2,
                         (emis_VI.SII_4069+emis_VI.SII_4076) AS ST2,
                         emis_VI.SII_6716 AS S2A,
                         emis_VI.SII_6731 AS S2B,
                         emis_VI.CaII_7291 AS Ca2A,
                         emis_VI.CaII_7324 AS Ca2B,
                         abundances.name AS Metal
                         FROM shock_params
                         INNER JOIN emis_VI ON emis_VI.ModelID=shock_params.ModelID
                         INNER JOIN abundances ON abundances.AbundID=shock_params.AbundID
                         WHERE shock_params.preshck_dens=1
                         AND abundances.name='Allen2008_SMC'
                         AND emis_VI.model_type='shock'
                         AND shock_params.ref='Allen08'
                         ORDER BY shck_vel, mag_fld;
                         """, con=db)
                         
n0 = pd.read_sql("""SELECT shock_params.shck_vel AS shck_vel, 
                         shock_params.mag_fld AS mag_fld,
                         emis_VI.HI_6563 AS Ha,
                         emis_VI.HI_4861 AS Hb,
                         emis_VI.NII_6583 AS N2,
                         emis_VI.NII_5755 AS NT2,
                         emis_VI.OI_6300 AS O1,
                         (emis_VI.OII_3727+emis_VI.OII_3729) AS O2,
                         (emis_VI.OII_7320+emis_VI.OII_7330) AS OT2,
                         emis_VI.OIII_5007 AS O3,
                         emis_VI.OIII_4363 AS OT3,
                         (emis_VI.SII_6716+emis_VI.SII_6731) AS S2,
                         (emis_VI.SII_4069+emis_VI.SII_4076) AS ST2,
                         emis_VI.SII_6716 AS S2A,
                         emis_VI.SII_6731 AS S2B,
                         emis_VI.CaII_7291 AS Ca2A,
                         emis_VI.CaII_7324 AS Ca2B,
                         abundances.name AS Metal
                         FROM shock_params
                         INNER JOIN emis_VI ON emis_VI.ModelID=shock_params.ModelID
                         INNER JOIN abundances ON abundances.AbundID=shock_params.AbundID
                         WHERE shock_params.preshck_dens=0.1
                         AND abundances.name='Allen2008_Solar'
                         AND emis_VI.model_type='shock'
                         AND shock_params.ref='Allen08'
                         ORDER BY shck_vel, mag_fld;
                         """, con=db)                         
                         
db.close()
                         
#%%
shock_vel = np.unique(n1s.shck_vel)
mag_fld100 = np.unique(n100.mag_fld)
mag_fld10 = np.unique(n10.mag_fld)
mag_fld1ts = np.unique(n1ts.mag_fld)
mag_fld1s = np.unique(n1s.mag_fld)
mag_fld1dop = np.unique(n1dop.mag_fld)
mag_fld1lmc = np.unique(n1lmc.mag_fld)
mag_fld1smc = np.unique(n1smc.mag_fld)
mag_fld0 = np.unique(n0.mag_fld)

#%%

def save_shock(shock_model, shock_vel, mag_fld, name):
    output = fits.HDUList()
    Ha, Hb, N2, NT2, O1, O2, OT2, O3, OT3, S2, ST2, S2A, S2B, Ca2A, Ca2B, V, B = [], [], [], [], [], [], [], [], [], [], [], [], [], [], [], [], []
    for i in range(len(shock_vel)):
        for j in range(len(mag_fld)):
            indx = np.where((shock_model.shck_vel == shock_vel[i]) & (shock_model.mag_fld==mag_fld[j]))[0]
            if (len(indx) != 1):
                print(i, j)
                break
            Ha.append(shock_model['Ha'][indx])
            Hb.append(shock_model['Hb'][indx])
            N2.append(shock_model['N2'][indx])
            NT2.append(shock_model['NT2'][indx])
            O1.append(shock_model['O1'][indx])
            O2.append(shock_model['O2'][indx])
            OT2.append(shock_model['OT2'][indx])
            O3.append(shock_model['O3'][indx]) 
            OT3.append(shock_model['OT3'][indx]) 
            S2.append(shock_model['S2'][indx])
            ST2.append(shock_model['ST2'][indx])
            S2A.append(shock_model['S2A'][indx])
            S2B.append(shock_model['S2B'][indx])
            Ca2A.append(shock_model['Ca2A'][indx])
            Ca2B.append(shock_model['Ca2B'][indx])
            V.append(shock_vel[i])
            B.append(mag_fld[j])
    output.append(fits.ImageHDU(np.array(Ha).flatten(), name = 'Ha'))
    output.append(fits.ImageHDU(np.array(Hb).flatten(), name = 'Hb'))
    output.append(fits.ImageHDU(np.array(N2).flatten(), name = 'N2'))
    output.append(fits.ImageHDU(np.array(NT2).flatten(), name = 'NT2'))
    output.append(fits.ImageHDU(np.array(O1).flatten(), name = 'O1'))
    output.append(fits.ImageHDU(np.array(O2).flatten(), name = 'O2'))
    output.append(fits.ImageHDU(np.array(OT2).flatten(), name = 'OT2'))
    output.append(fits.ImageHDU(np.array(O3).flatten(), name = 'O3'))
    output.append(fits.ImageHDU(np.array(OT3).flatten(), name = 'OT3'))
    output.append(fits.ImageHDU(np.array(S2).flatten(), name = 'S2'))
    output.append(fits.ImageHDU(np.array(ST2).flatten(), name = 'ST2'))
    output.append(fits.ImageHDU(np.array(S2A).flatten(), name = 'S2A'))
    output.append(fits.ImageHDU(np.array(S2B).flatten(), name = 'S2B'))
    output.append(fits.ImageHDU(np.array(Ca2A).flatten(), name = 'Ca2A'))
    output.append(fits.ImageHDU(np.array(Ca2B).flatten(), name = 'Ca2B'))
    output.append(fits.ImageHDU(np.array(V).flatten(), name = 'V'))
    output.append(fits.ImageHDU(np.array(B).flatten(), name = 'B'))
    output.writeto('./{}.fits'.format(name),overwrite=True)

save_shock(n100, shock_vel, mag_fld100, 'shock_100sol')
save_shock(n10, shock_vel, mag_fld10, 'shock_10sol')
save_shock(n1ts, shock_vel, mag_fld1ts, 'shock_1twicesol')
save_shock(n1s, shock_vel, mag_fld1s, 'shock_1sol')
save_shock(n1dop, shock_vel, mag_fld1dop, 'shock_1dop')
save_shock(n1lmc, shock_vel, mag_fld1lmc, 'shock_1lmc')
save_shock(n1smc, shock_vel, mag_fld1smc, 'shock_1smc')
save_shock(n0, shock_vel, mag_fld0, 'shock_0')

#%%
#   Open shock model

def open_shock(shock_name, shock_vel = [], mag_fld = []):
    lib = {}
    shock_model = fits.open('./shock_{}.fits'.format(shock_name))
    Ha, Hb, N2, NT2, O1, O2, OT2, O3, OT3, S2, ST2, S2A, S2B, Ca2A, Ca2B, V, B = [], [], [], [], [], [], [], [], [], [], [], [], [], [], [], [], []
    if (len(shock_vel) == 0):
        shock_vel = np.unique(shock_model['V'].data)
    if (len(mag_fld) == 0):
        mag_fld = np.unique(shock_model['B'].data)
    for i in range(len(shock_vel)):
        for j in range(len(mag_fld)):
            indx = np.where((shock_model['V'].data == shock_vel[i]) & (shock_model['B'].data ==mag_fld[j]))[0]
            if (len(indx) != 1):
                print(i, j)
                break
            Ha.append(shock_model['Ha'].data[indx])
            Hb.append(shock_model['Hb'].data[indx])
            N2.append(shock_model['N2'].data[indx])
            NT2.append(shock_model['NT2'].data[indx])
            O1.append(shock_model['O1'].data[indx])
            O2.append(shock_model['O2'].data[indx])
            OT2.append(shock_model['OT2'].data[indx])
            O3.append(shock_model['O3'].data[indx]) 
            OT3.append(shock_model['OT3'].data[indx]) 
            S2.append(shock_model['S2'].data[indx])
            ST2.append(shock_model['ST2'].data[indx])
            S2A.append(shock_model['S2A'].data[indx])
            S2B.append(shock_model['S2B'].data[indx])
            Ca2A.append(shock_model['Ca2A'].data[indx])
            Ca2B.append(shock_model['Ca2B'].data[indx])
            V.append(shock_vel[i])
            B.append(mag_fld[j])
    lib['Ha'] = np.array(Ha).flatten()
    lib['Hb'] = np.array(Hb).flatten()
    lib['N2'] = np.array(N2).flatten()
    lib['NT2'] = np.array(NT2).flatten()
    lib['O1'] = np.array(O1).flatten()
    lib['O2'] = np.array(O2).flatten()
    lib['OT2'] = np.array(OT2).flatten()
    lib['O3'] = np.array(O3).flatten()
    lib['OT3'] = np.array(OT3).flatten()
    lib['S2'] = np.array(S2).flatten()
    lib['ST2'] = np.array(ST2).flatten()
    lib['S2A'] = np.array(S2A).flatten()
    lib['S2B'] = np.array(S2B).flatten()
    lib['Ca2A'] = np.array(Ca2A).flatten()
    lib['Ca2B'] = np.array(Ca2B).flatten()
    lib['V'] = np.array(V).flatten()
    lib['B'] = np.array(B).flatten()
    for i in lib:
        lib[i] = lib[i].reshape(len(shock_vel), len(mag_fld))
    return lib

sn100 = open_shock('100sol')
sn10 = open_shock('10sol')
sn1ts = open_shock('1twicesol')
sn1s = open_shock('1sol')
sn1dop = open_shock('1dop')
sn1lmc = open_shock('1lmc')
sn1smc = open_shock('1smc')
sn0 = open_shock('0')


#%%
#   Plotting grid plots for specific lines

for i in sn10:
    sn10[i] = sn10[i][:17:4]
    sn10[i] = np.delete(sn10[i], 0, axis = 0)    
    sn10[i] = np.delete(sn10[i], [1, 2, 3, 4, 6, 8, 9, 12, 13, 14, 15, 16], axis = 1)    

for i in sn1s:
    sn1s[i] = sn1s[i][:17:4]
    sn1s[i] = np.delete(sn1s[i], 0, axis = 0)    
    sn1s[i] = np.delete(sn1s[i], [1, 4, 7], axis = 1)

for i in sn1lmc:
    sn1lmc[i] = sn1lmc[i][:17:4]
    sn1lmc[i] = np.delete(sn1lmc[i], 0, axis = 0)    
    sn1lmc[i] = np.delete(sn1lmc[i], [1, 4, 7], axis = 1)
    
for i in sn1ts:
    sn1ts[i] = sn1ts[i][:17:4]
    sn1ts[i] = np.delete(sn1ts[i], 0, axis = 0)    
    sn1ts[i] = np.delete(sn1ts[i], [1, 4, 7], axis = 1)
    
for i in sn0:
    sn0[i] = sn0[i][:17:4]
    sn0[i] = np.delete(sn0[i], 0, axis = 0)    
    sn0[i] = np.delete(sn0[i], [1, 2, 3, 4, 5, 7, 8, 10, 13, 14, 15, 16, 17], axis = 1)
    
#%%
rn1s = sn1s['S2B']/sn1s['S2A']
rn1ts = sn1ts['S2B']/sn1ts['S2A']
rn1lmc = sn1lmc['S2B']/sn1lmc['S2A']
rn10 = sn10['S2B']/sn10['S2A']
rn0 = sn0['S2B']/sn0['S2A']

#%%
#   Import pyneb for atoms
diags = pn.Diagnostics()
tds2 = pn.Atom('S', 2)

#e_den = tds2.getTemDen(rn1s[2][0], tem = 10000, wave1 = 6731, wave2 = 6716)

def get_den(shock):
    out = np.zeros((len(shock), len(shock[0])))
    for i in range(len(shock)):
        for j in range(len(shock[i])):
            out[i][j] = round(tds2.getTemDen(shock[i][j], tem = 10000, wave1 = 6731, wave2 = 6716), 3)
    return out

dn1s = get_den(rn1s)
dn1ts = get_den(rn1ts)
dn1lmc = get_den(rn1lmc)
dn10 = get_den(rn10)
dn0 = get_den(rn0)

#%%
def table(d, title):
    temp = np.column_stack((sn0['V'][:,1], d))
    header = []
    header.append(title)
    header.append('0')
    header.append('1')
    header.append('2')
    header.append('4')
    header.append('5')
    output = []
    output.append(header)
    for i in range(len(temp)):
        output.append(temp[i])
    print(tabulate(output, headers =  'firstrow', tablefmt = 'pipe'))
    
table(dn1s, 'n = 1, solar')
print('\n')
table(dn1ts, 'n = 1, twicesolar')
print('\n')
table(dn1lmc, 'n = 1, lmc')
print('\n')
table(dn10, 'n = 10, solar')
print('\n')
table(dn0, 'n = 0.1, solar')
    
#%%
"""
cahbn1s = (sn1s['Ca2A']/sn1s['Ca2B'])/sn1s['Hb']
cahbn1ts = (sn1ts['Ca2A']/sn1ts['Ca2B'])/sn1ts['Hb']
cahbn1lmc = (sn1lmc['Ca2A']/sn1lmc['Ca2B'])/sn1lmc['Hb']
cahbn10 = (sn10['Ca2A']/sn10['Ca2B'])/sn10['Hb']
cahbn0 = (sn0['Ca2A']/sn0['Ca2B'])/sn0['Hb']
"""
cahbn1s = (sn1s['Ca2A'])/sn1s['Hb']
cahbn1ts = (sn1ts['Ca2A'])/sn1ts['Hb']
cahbn1lmc = (sn1lmc['Ca2A'])/sn1lmc['Hb']
cahbn10 = (sn10['Ca2A'])/sn10['Hb']
cahbn0 = (sn0['Ca2A'])/sn0['Hb']

table(cahbn1s, 'n = 1, solar')
print('\n')
table(cahbn1ts, 'n = 1, twicesolar')
print('\n')
table(cahbn1lmc, 'n = 1, lmc')
print('\n')
table(cahbn10, 'n = 10, solar')
print('\n')
table(cahbn0, 'n = 0.1, solar')
 