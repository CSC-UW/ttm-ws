"""Both signals in one raw Open Ephys acquisition, read from its continuous.dat: the 7 to 8.6 kHz
peaks found as clean.py finds them, their intervals and rate, the 15 to 25 Hz peak of their envelope's
spectrum, the 300-sample mean cycle (phase = the board's sample number mod 300) on the channels where
it is largest, high-passed at 300 Hz and median referenced, against a 301-sample control, and, with an
IMU stream, the share of samples that repeat the previous quaternion, their lag after the last burst
on a line fitted to the IMU timestamps against sample numbers, and the timestamps' residuals from that
line by lag, and how far the cycle's trough comes before the timestamps' floor and the line.
~/projects/ttm-ws/.venv/bin/python acquisition_probe.py "LABEL|RECORDING_DIR|START_S" [...] [--duration 60]"""
import argparse
import json
import os

import numpy as np
import scipy.signal as ss

FS=30000.
def probe(recdir, t_s=600., dur=120., label=''):
    cont=os.path.join(recdir,'continuous')
    nd=[d for d in os.listdir(cont) if d.endswith('acquisition_board')][0]
    ob=json.load(open(os.path.join(recdir,'structure.oebin')))
    ent=[e for e in ob['continuous'] if e['folder_name'].rstrip('/')==nd][0]
    nch=ent['num_channels']; names=[c['channel_name'] for c in ent['channels']]
    raw=np.memmap(os.path.join(cont,nd,'continuous.dat'),dtype='<i2',mode='r').reshape(-1,nch)
    nts=np.load(os.path.join(cont,nd,'timestamps.npy'),mmap_mode='r')
    nsn=np.load(os.path.join(cont,nd,'sample_numbers.npy'),mmap_mode='r')
    n=raw.shape[0]
    a=int(min(t_s*FS,max(0,n-dur*FS-1))); e=int(min(n,a+dur*FS))
    nneu=min(64,nch)
    x=np.asarray(raw[a:e,:nneu]).astype(np.float32)
    print(f'== {label} {recdir}\n   {n/FS/3600:.2f} h, {nch} ch (first names {names[:2]}, last {names[-2:]}), plugin {ob.get("GUI version")}, block {a/FS:.0f}-{e/FS:.0f} s; neural sn0 {int(nsn[0])} (mod 300 = {int(nsn[0])%300})')
    sos=ss.butter(4,[7000,8600],btype='bandpass',fs=FS,output='sos')
    p=(ss.sosfiltfilt(sos,x,axis=0)**2).sum(1)
    env=np.convolve(p,np.ones(30)/30,'same')
    thr=np.median(env)+10*np.median(np.abs(env-np.median(env)))
    pk,_=ss.find_peaks(env,height=thr,distance=900)
    d=np.diff(pk)
    inb=(d>1433)&(d<1557)
    print(f'   7-8.6 kHz peaks: {len(pk)} in {dur:.0f} s; intervals median {np.median(d) if len(d) else np.nan}, share within 2 ms of 49.8 ms {inb.mean() if len(d) else np.nan:.3f}; rate from those {FS/d[inb].mean() if inb.sum()>10 else np.nan:.4f} Hz')
    # spectrum of envelope
    ed=env[:len(env)//30*30].reshape(-1,30).mean(1); ed=ed-ed.mean()
    f,P=ss.periodogram(ed,fs=1000.,window='hann')
    m=(f>15)&(f<25); j=np.argmax(P[m]); 
    print(f'   envelope spectrum 15-25 Hz: peak at {f[m][j]:.3f} Hz, {P[m][j]/np.median(P[m]):.0f} x median')
    # 300-sample cycle on high-passed data
    hp=ss.sosfiltfilt(ss.butter(3,300,btype='highpass',fs=FS,output='sos'),x,axis=0)
    hp=hp-np.median(hp,1,keepdims=True)
    off=(-(int(nsn[0])+a))%300
    k=(len(hp)-off)//300
    m_=hp[off:off+k*300].reshape(k,300,-1).mean(0)
    sd=np.median(np.abs(hp),0)/0.6745
    r=np.ptp(m_,0)/sd
    o=np.argsort(r)[::-1][:5]
    print(f'   300-sample mean cycle (phase = board sample number mod 300), p2p/noise top channels: {[(names[i],round(float(r[i]),2),int(m_[:,i].argmin())) for i in o]} (name, p2p in sd, trough phase); median over channels {np.median(r):.2f}')
    # control period 301
    k2=(len(hp))//301; m2=hp[:k2*301].reshape(k2,301,-1).mean(0); print(f'   control 301-sample cycle p2p/noise max {np.max(np.ptp(m2,0)/sd):.2f}')
    # IMU
    imu=[d for d in os.listdir(cont) if 'IMU' in d]
    if imu:
        di=os.path.join(cont,imu[0])
        sn=np.load(di+'/sample_numbers.npy'); ts=np.load(di+'/timestamps.npy')
        ient=[e_ for e_ in ob['continuous'] if e_['folder_name'].rstrip('/')==imu[0]][0]
        inames=[c['channel_name'] for c in ient['channels']]
        ir=np.memmap(di+'/continuous.dat',dtype='<i2',mode='r').reshape(-1,ient['num_channels'])
        qc=[i for i,nm in enumerate(inames) if nm.startswith('Quat')]
        q=np.asarray(ir[:,qc]); stale=np.r_[False,np.all(q[1:]==q[:-1],axis=1)]
        kk=(sn-sn[0]).astype(float); sl,ic=np.polyfit(kk,ts,1); res=(ts-(ic+sl*kk))*FS
        fr=(ic+sl*kk-float(nts[0]))*FS   # frames from neural start
        print(f'   IMU: {len(sn)} samples, stale {stale.mean():.4f}, line phase (board sample number mod 300) {np.median((fr+int(nsn[0]))%300):.1f}, floor resid {np.percentile(res,0.5):.1f} frames, Temp range {np.asarray(ir[:,inames.index("Temp")]).min()}..{np.asarray(ir[:,inames.index("Temp")]).max()}')
        line_ph = float(np.median((fr + int(nsn[0])) % 300)); floor_ph = line_ph + float(np.percentile(res, 0.5))
        tr = int(m_[:, o[0]].argmin())
        print(f'   trough on {names[o[0]]} (phase {tr}) is {(floor_ph - tr) % 300:.1f} frames before the timestamps\' floor '
              f'and {(line_ph - tr) % 300:.1f} before the fitted line')
        if len(pk)>100 and inb.mean()>0.8:
            pka=pk+a
            sel=(fr>pka[0])&(fr<pka[-1])
            i=np.searchsorted(pka,fr[sel])-1; ok=np.diff(pka)[i]<1600
            lag=(fr[sel]-pka[i])[ok]; st=stale[sel][ok]; rr=res[sel][ok]
            hs,_=np.histogram(lag[st],np.arange(0,1500,50)); ho,_=np.histogram(lag[~st],np.arange(0,1500,50))
            print('   stale by lag after burst (50-frame bins):',hs.tolist()); print('   other:',ho.tolist())
            print('   median ts residual by lag (100-frame bins):',[round(float(np.median(rr[(lag>=b)&(lag<b+100)])),0) for b in range(0,1500,100)])
    else: print('   no IMU stream')
    return pk+a
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("acquisitions", nargs="+")
    ap.add_argument("--duration", type=float, default=60.0)
    a = ap.parse_args()
    for arg in a.acquisitions:
        lab, rd, t = arg.split("|")
        probe(rd, float(t), dur=a.duration, label=lab)
