#!/usr/bin/env python3
"""Independent figure checks for Clos et al., PRL 117, 170401 (2016).
Prepared with OpenAI Codex, 2026-12-18. Exploratory, read-only.

Run   OPENBLAS_NUM_THREADS=1 python clos_figure_check.py AUTHOR_PDF REPO_DIR
Use https://arxiv.org/pdf/1509.07712 (v2, SHA-256 below) and a checkout of
https://github.com/uwarring82/clos-prl-2016-sandbox at
d7b674b9b770322bfa85213e78ef5297bc8d50f5. Only the data files are read.
Dependencies used here: Python 3.12, numpy 2.3.5, scipy 1.17.0, PyMuPDF 1.26.6.
The object indices are zero-based in get_drawings(), with page numbers one-based.
The PDF digest and drawing counts guard against applying these to other artwork.
For a different PDF, including the final typeset article, recalibrate all panels.
Reconstructed observables are in spin units. Frequencies are ordinary MHz.
No external connections. STD uses S-1 except where explicitly noted.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, expm
import pymupdf as fitz

PDF = '0dd7df622db29577dfcc9575e295ad694bf357c0a8fb9a81bd69ef74afb23e51'
HASHES = {
 '1ion_wz0_exp.dat':'36b85d340056953fa18a4fd033afdaf6e69cc34f824a66dfc03f569b2c74564f',
 '1ion_wz0_num_nc20.dat':'bf952864249c42cf0f3d69272d920988c2b27fb09a88ca6f20710152db58ea3d',
 'old_1ion_nums.txt':'02ac4761526073b679cde6f17706f9505579451a8e356ba7a8a5aacb7ef1f7b5',
 'old_2ion_nums.txt':'93f02d450e305765b9d37dfb7c09d5547f281eebd1aaade1383822155b4bceab',
 'old_3ion_nums.txt':'d9910c7d59bfdd1e7912fb29ec533eb7f1180c9ba6e35cc0e07fdbfc3b3e0894'}
def checked(file, digest):
    data = file.read_bytes()
    if file.suffix != '.pdf':
        data = data.replace(b'\r\n',b'\n')
    if sha256(data).hexdigest() != digest:
        raise ValueError(f'Unrecognized file {file}. Recheck source version.')
    return file

def rms(v):
    return float(np.sqrt(np.mean(np.square(v))))

def anchors(obj):
    seg = obj['items']
    assert all(o[0]=='c' for o in seg)
    # Bézier endpoints, excluding both control points of every segment.
    return np.array([seg[0][1]]+[o[-1] for o in seg]).T

def markers(seq):
    return np.array([((v.x0+v.x1)/2,(v.y0+v.y1)/2) for v in
                     (item['rect'] for item in seq)]).T

def axis(obj, i, labels):
    pts = np.array([o[1][i] for o in obj['items'][::2]])
    return np.poly1d(np.polyfit(pts,labels,1))

def thermal_ed(x, nc, rabi=.735, det=0., nbar=.75, axial=.724):
    """Finite displacement. Propagate via energy gaps. Initial spin = +1."""
    eta = 2*np.pi*np.sqrt(2)/279.65e-9 * np.sqrt(
        1.05457173e-34/(2*25*1.66e-27*2*np.pi*axial*1e6))
    k = np.arange(nc+1)
    a = np.diag(np.sqrt(k[1:]),1)
    f = rabi/2 * expm(1j*eta*(a+a.T))
    h0 = np.diag(axial*k)
    h = np.block([[h0+np.eye(nc+1)*det, f], [f.conj().T,h0]])
    E,V = eigh(h)
    U = V[:nc+1]
    p = (nbar/(nbar+1))**k
    p /= p.sum()
    rho = U.conj().T @ (p[:,None]*U)
    Z = 2*U.conj().T @ U - np.eye(len(E))
    phase = np.exp(-2j*np.pi*np.outer(x/rabi,E))
    z = ((phase @ (rho*Z.T))*phase.conj()).sum(axis=1).real
    deff = p @ (1/np.sum(np.abs(U)**4,axis=1))
    return z, float(deff)

def panel(D, curve, frame, start, stop, err):
    x0, top, x13, bottom = D[frame]['rect']
    depth = (bottom-top)/2
    xp = lambda z: (z-x0)*13/(x13-x0)
    yp = lambda z: ((top+bottom)/2-z)/depth
    x,y = anchors(D[curve])
    t,z = markers(D[start:stop])
    s = np.array([(D[k+2]['rect'].y0-D[k]['rect'].y0)/(2*depth)
                  for k in range(err,err+4*len(z),4)])
    assert len(x)==201 and np.all(s>0)
    return xp(x),yp(y),xp(t),yp(z),s

def boot(vals):
    # 100,000 independent resamples. Same seed for each sensitivity test.
    b = np.random.default_rng(20261218).choice(vals,(100000,len(vals)))
    means, sds = b.mean(axis=1), b.std(axis=1,ddof=1)
    return np.array([means.mean(),means.std(ddof=1),sds.mean(),sds.std(ddof=1)])

def fig3(E,n):
    mu,delta,xa,ya,w = [(88,554,92,640,.724),(244,663,249,789,.707),
                       (335,822,341,872,.707)][n-1]
    X = axis(E[xa],0,range(5))
    M = axis(E[xa+1],1,[-.3,0,.3,.6])
    S = axis(E[ya],1,[0,.1,.2,.3])
    x,y = anchors(E[mu])
    x2,z = anchors(E[delta])
    assert np.max(abs(x-x2)) < .01
    return X(x)*w,M(y),S(z)

def run(pdf,repo):
    src = repo/'numerics'/'params'/'ref'
    data = {n: np.loadtxt(checked(src/n,h)).T for n,h in HASHES.items()}
    with fitz.open(checked(pdf,PDF)) as doc:
        D,E,F = [doc[i].get_drawings() for i in [2,3,4]]
    assert [len(x) for x in [D,E,F]] == [4809,1059,933]
    x,ref = data['1ion_wz0_num_nc20.dat']
    t,y,s = data['1ion_wz0_exp.dat']
    a,az,at,ay,ae = panel(D,1,364,366,455,5)
    b,bz,bt,by,be = panel(D,457,827,829,919,461)
    z10,deff10 = thermal_ed(x,10)
    z20,deff20 = thermal_ed(x,20)
    print('2a | independent ED RMS vs file, nc 10 and 20',rms(z10-ref),rms(z20-ref))
    assert rms(z10-ref) < 1e-10
    visible = (t>=0)&(t<=13)
    print('2a | marker count, time RMS, spin RMS, error-bar RMS vs file',
          len(at),rms(at-t[visible]),rms(ay-y[visible]),rms(ae-s[visible]))
    # Match in order on the original sampling grid, not at rounded PDF times.
    for keep in [x<=13,x>=0]:
        print('2a | knots, RMS n10, RMS n20, max time error',keep.sum(),
              rms((az-z10)[keep]),rms((az-z20)[keep]),max(abs(a-x)[keep]))
    # Assume same physical sampling interval of 0.1 us as panel a.
    om = round(float(b[-1]/20),3)
    xb = om*.1*np.arange(len(b))
    mask = xb<=13
    trials = np.arange(600,851,5)/1000
    score = [rms((thermal_ed(xb,10,om,f)[0]-bz)[mask]) for f in trials]
    det = trials[np.argmin(score)]
    print('2b | inferred drive, selected detuning, knots, max time error',
          om,det,mask.sum(),max(abs(xb-b)))
    for nc in (10,20):
        predicted = thermal_ed(xb,nc,om,det)[0]
        print('2b | cutoff, in-frame RMS, full path RMS',nc,
              rms((predicted-bz)[mask]),rms(predicted-bz))
    for label,v,err in [('a',ay,ae),('b',by,be)]:
        print('2'+label+' | count, median effective binomial denominator, RMS at 400 and 500',
              len(v),np.median((1-v*v)/err**2),
              *[rms(err-np.sqrt((1-v*v)/r)) for r in (400,500)])
    # Full rectangles include all histogram bins with nonzero height.
    H = axis(D[4787],1,[0,5,10,15])
    B = axis(D[4786],0,[-.6,-.3,0,.3,.6])
    rects = [o[1] for o in D[4776]['items'] if o[0]=='re']
    bins = {round(float(B((o.x0+o.x1)/2)),2): round(float(H(o.y0)-H(o.y1)))
            for o in rects}
    counts = np.array([bins.get(k/20,0) for k in range(-20,21)])
    inside = by[(bt>=1)&(bt<=13)]
    obs = np.histogram(inside,(np.arange(-20,22)-.5)/20)[0]
    print('2c | histogram total and in-window 2b markers',counts.sum(),len(inside))
    print('2c | histogram minus visible counts by bin',
          {i/20:int(v) for i,v in enumerate(counts-obs,-20) if v})
    print('2a | fixed-parameter ED on experimental times')
    y10 = thermal_ed(t,10)[0]
    y20 = thermal_ed(t,20)[0]
    for keep in [visible,(t>=1)&(t<=13),(t>=1)&(t<7),(t>=7)&(t<=13)]:
        p = y10[keep]
        q = y[keep]
        print('n, measured mean/SD, ED mean/SD, RMS10, RMS20, RMS between models',
              len(p),q.mean(),q.std(ddof=1),p.mean(),p.std(ddof=1),rms(p-q),
              rms(y20[keep]-q),rms(y20[keep]-p))
    j = np.argmax(np.where(visible,abs(y10-y),-1))
    print('Largest in-frame difference at x, data, ED, graphic half-bar',
          t[j],y[j],y10[j],ae[np.argmin(abs(at-t[j]))])
    print('3 | experimental window check. Mean, raw sample SD, bootstrap mean/SE and SD/SE')
    for keep in [(t>=1)&(t<=13),t>=1]:
        v = y[keep]
        print(len(v),v.mean(),v.std(ddof=1),boot(v))
    M = axis(E[93],1,[-.3,0,.3,.6])
    S = axis(E[640],1,[0,.1,.2,.3])
    for i in range(3):
        print('3 | one of three zero-detuning points, mean, ±, SD, ±',
              M(markers(E[95+i:96+i])[1][0]),abs(M[1])*E[1+4*i]['rect'].height,
              S(markers(E[642+i:643+i])[1][0]),abs(S[1])*E[555+4*i]['rect'].height)
    for n in (1,2,3):
        f,m,d = fig3(E,n)
        t0,a0,b0 = data[f'old_{n}ion_nums.txt']
        # Only exact nominal intersections, positive detuning, no interpolation.
        j,k = np.where((abs(f[:,None]-t0)<.00025)&(t0>0))
        assert len(j)==7
        print('3 | N, path/table lengths, shared MHz, mean and SD RMS',n,len(f),len(t0),
              t0[k],rms(m[j]-a0[k]),rms(d[j]-b0[k]))
        if n==1:
            print('3 | ED at 0, mean/SD',m[4],d[4])
            print('3 | at 0.6 MHz, ED and table mean/SD',m[j[1]],d[j[1]],a0[k[1]],b0[k[1]])
    x4,y4 = markers(F[440:443])
    print('4b | first three N=1 markers, D_eff and fluctuation',
          axis(F[922],0,np.arange(6)*10)(x4),axis(F[923],1,[0,.1,.2,.3])(y4))
    print('Eq. 5 at 2a parameters, nc=10 and 20',deff10,deff20)

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('author_pdf',type=Path)
    parser.add_argument('checkout',type=Path)
    args = parser.parse_args()
    run(args.author_pdf,args.checkout)
