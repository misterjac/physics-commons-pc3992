"""Digitize black circle centres in Shen et al., Nature 610, Fig. 3a,c."""
import hashlib
from io import BytesIO
from math import cos, sin, pi
from pathlib import Path
import sys
from urllib.request import urlopen
from PIL import Image

URL=('https://media.springernature.com/full/springer-static/image/'
     'art%3A10.1038%2Fs41586-022-05228-5/MediaObjects/41586_2022_5228_Fig3_HTML.png')
raw=Path(sys.argv[1]).read_bytes() if len(sys.argv)>1 else urlopen(URL,timeout=30).read()
assert hashlib.sha256(raw).hexdigest()=='1969b740e42e95a910b752594733c0c04186b5e3c5277f7ec22fc5db9ccf2de7'
im=Image.open(BytesIO(raw)).convert('RGB')
assert im.size==(1406,1389)
pix=im.load()


def center(x0,y0):
    # Half-pixel grid; fit the black marker circumference, independently of the blue line.
    candidates=[]
    for dx in range(-5,6):
        for dy in range(-7,8):
            x,y=x0+dx/2,y0+dy/2
            for r in (9.5,10,10.5):
                hits=sum(max(pix[round(x+r*cos(k*pi/90)),round(y+r*sin(k*pi/90))])<110
                         for k in range(180))
                candidates.append((hits,-(dx*dx+dy*dy),x,y))
    hits,_,x,y=max(candidates)
    assert hits>72
    return x,y


if __name__=='__main__':
    # Both axes calibrated from major tick centres. Guesses locate the rings, not their ordinate value.
    for tau,xa,ya,xc,yc in [(100,445,284,345,984),(1000,520,203,470,1012),
                             (10000,595,243,593,1149),(20000,618,277,630,1210)]:
        xa,ya=center(xa,ya)
        xc,yc=center(xc,yc)
        td=10**((268.75-ya)/109.85)
        md=10**(-18+(1097.1-yc)/101.9)
        ta=10**((xa-371.6)/74.8+1)
        tc=10**((xc-98.5)/124.0)
        t2=md*tc/3**.5*1e15
        assert abs(ta/tau-1)<.06 and abs(tc/tau-1)<.06
        assert abs(t2/td-1)<.1
        print(f'nominal {tau:5} s: Fig 3a t={ta:.1f} s ({xa:.1f},{ya:.1f}) TDEV {td:.3f} fs; '
              f'Fig 3c t={tc:.1f} s ({xc:.1f},{yc:.1f}) MDEV {md:.3e}, equivalent {t2:.3f} fs')
