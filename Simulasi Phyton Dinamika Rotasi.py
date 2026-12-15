"""Simulasi rotor. Semua parameter fisika dalam SI kecuali putaran awal (rpm)."""
import argparse
import csv
import json

import subprocess
import shutil
from math import exp, isclose, isfinite, log, pi
from pathlib import Path

ROOT = Path(__file__).resolve().parent
NAMA = ['Redaman rendah', 'Standar', 'Redaman tinggi', 'Rotor ringan', 'Rotor berat']


def jumlah_langkah(T, dt):
    n = round(T/dt)
    if not isclose(n*dt, T, abs_tol=1e-10) or n > 500000:
        raise ValueError(f'{T} s harus habis dibagi {dt} s dan maksimal 500000 langkah.')
    return n


def simulasi(I, b, w0, dt, akhir, euler=False):
    """Kembalikan waktu, kecepatan sudut dan sudut untuk setiap langkah."""
    def f(w):
        return -(b/I)*w
    w, sudut = w0, 0.
    hasil = [(0., w, sudut)]
    for i in range(1, jumlah_langkah(akhir, dt)+1):
        if euler:
            sudut += dt*w
            w += dt*f(w)
        else:
            u = w + dt*f(w)/2
            v = w + dt*f(u)/2
            z = w + dt*f(v)
            sudut += dt/6*(w + 2*u + 2*v + z)
            w += dt/6*(f(w) + 2*f(u) + 2*f(v) + f(z))
        hasil.append((i*dt, w, sudut))
    return hasil


def ambang(data, fraksi):
    target = fraksi*data[0][1]
    for (t,w1,_),(t2,w2,_) in zip(data,data[1:]):
        if w2 <= target <= w1:
            return t+(t2-t)*(w1-target)/(w1-w2)
    return None


def galat(I,b,w0,dt,T,euler):
    pasangan = []
    for t,w,_ in simulasi(I,b,w0,dt,T,euler):
        teori = w0*exp(-b*t/I)
        beda = abs(w-teori)
        pasangan.append((100*beda/teori,beda))
    return tuple(map(max,zip(*pasangan)))


def validasi(p):
    for k in ['rpm','I','b','durasi','dt','dt_euler','durasi_galat']:
        if not isfinite(p[k]) or p[k] <= 0:
            raise ValueError(f'{k} harus positif dan berhingga.')
    for k in ['faktor_I','faktor_b']:
        a,b = p[k]
        if not (0 < a < 1 < b and isfinite(b)):
            raise ValueError(f'{k} perlu satu faktor di bawah dan satu di atas 1.')
    if not p['sampel'] or not p['langkah_galat']:
        raise ValueError('Daftar waktu dan langkah galat harus terisi.')
    for h in [p['dt'],p['dt_euler']]:
        jumlah_langkah(p['durasi'],h)
        for t in p['sampel']:
            if not 0 <= t <= p['durasi']:
                raise ValueError('Waktu sampel di luar durasi.')
            jumlah_langkah(t,h)
    for h in p['langkah_galat']:
        if not 0 < h < p['I']/p['b']:
            raise ValueError('Pilih langkah galat di antara 0 dan I/b agar Euler meluruh monoton.')
        jumlah_langkah(p['durasi_galat'],h)
    if p['dt_euler'] >= p['I']/p['b'] or p['dt'] >= p['I']/p['b']*min(p['faktor_I'][0],1/p['faktor_b'][1]):
        raise ValueError('Perkecil langkah waktu relatif terhadap konstanta waktu.')


def ekspor(folder, nomor, judul, baris):
    """CSV dan baris LaTeX berasal dari data yang sama."""
    nama = folder/f'tabel{nomor}'
    with nama.with_suffix('.csv').open('w',newline='',encoding='utf-8-sig') as f:
        tulis = csv.writer(f)
        tulis.writerow(judul)
        tulis.writerows(baris)
    def format_sel(k,x):
        if x is None:
            return '--'
        if isinstance(x,str):
            return x
        if nomor == 3 and k >= 3:
            a,e = f'{x:.3e}'.split('e')
            teks = a+'E'+str(int(e))
        elif nomor == 4 and k == 0:
            teks = f'{x:g}'
        elif nomor == 3 and k in (1,2):
            teks = f'{x:.4f}'
        elif nomor == 3 and k == 0:
            teks = f'{x:.2f}' if x >= 0.01 else f'{x:g}'
        else:
            teks = f'{x:.2f}'
        return teks.replace('.',',')
    with nama.with_suffix('.tex').open('w',encoding='utf8') as f:
        for row in baris:
            print(' & '.join(format_sel(k,x) for k,x in enumerate(row)),r'\\',file=f)


def jalankan(p, folder, grafik='auto'):
    validasi(p)
    I,b,T,h,he = (p[k] for k in ['I','b','durasi','dt','dt_euler'])
    w0 = p['rpm']*2*pi/60
    rendah,tinggi = p['faktor_b']
    ringan,berat = p['faktor_I']
    kasus = [(I,b*rendah),(I,b),(I,b*tinggi),(I*ringan,b),(I*berat,b)]
    data = [simulasi(i,r,w0,h,T) for i,r in kasus]
    eu = simulasi(I,b,w0,he,T,True)
    ringkasan, cek = [], []
    for nama,(i,r),a in zip(NAMA,kasus,data):
        tau = i/r
        t5,t1 = ambang(a,.05),ambang(a,.01)
        N = a[-1][2]/(2*pi)
        ringkasan.append([nama,tau,.5*i*w0**2,tau*log(20),t5,t1,N])
        if t5 is None or t1 is None:
            print(nama, 'belum mencapai semua ambang. Perpanjang durasi.')
        cek.append([nama,i,r,tau*log(100),w0*tau*(1-exp(-T/tau))/(2*pi),
                    max(abs(w-w0*exp(-t/tau)) for t,w,_ in a)])
    error = [[dt,*galat(I,b,w0,dt,p['durasi_galat'],True),
              *galat(I,b,w0,dt,p['durasi_galat'],False)] for dt in p['langkah_galat']]
    sampel = []
    for t in p['sampel']:
        a,v,c = [d[round(t/h)][1] for d in data[:3]]
        sampel.append([t,a,v,w0*exp(-t*b/I),c,eu[round(t/he)][1],.5*I*v*v])
    folder.mkdir(parents=True,exist_ok=True)
    (folder/'pengaturan.json').write_text(json.dumps(p,indent=2),encoding='utf8')
    ekspor(folder,2,['skenario','tau_s','energi_awal_J','teori_5_s','RK4_5_s','RK4_1_s','putaran'],ringkasan)
    ekspor(folder,3,['dt_s','Euler_persen','Euler_rad_s','RK4_persen','RK4_rad_s'],error)
    ekspor(folder,4,['t_s','rendah_rad_s','standar_rad_s','teori_rad_s','tinggi_rad_s','Euler_rad_s','energi_J'],sampel)
    with (folder/'verifikasi.csv').open('w',newline='',encoding='utf8') as f:
        w = csv.writer(f)
        w.writerow(['skenario','I_kg_m2','b_Nm_s_rad','teori_1_s','putaran_teori','galat_maks_RK4_rad_s'])
        w.writerows(cek)
    with (folder/'kipas.dat').open('w') as f:
        print('# t rendah standar tinggi ringan berat Ek Edis E0',file=f)
        for row in zip(*data):
            E = .5*I*row[1][1]**2
            E0 = .5*I*w0**2
            print(row[0][0],*(r[1] for r in row),E,E0-E,E0,file=f)
    for nama,rows in [('galat.dat',error),('euler.dat',[(t,v) for t,v,_ in eu])]:
        with (folder/nama).open('w') as f:
            for row in rows:
                print(*row,file=f)
    if grafik == 'auto':
        grafik = 'gnuplot' if shutil.which('gnuplot') else 'wasm'
    if grafik == 'gnuplot':
        subprocess.run(['gnuplot',str(ROOT/'plot.gp')],cwd=folder,check=True)
    elif grafik == 'wasm':
        # Gnuplot membuat kurva SVG. Sharp dan Pillow hanya mengonversi format.
        if not shutil.which('node'):
            raise ValueError('Pasang Gnuplot desktop atau ikuti panduan WebAssembly dalam README.md.')
        from PIL import Image
        subprocess.run(['node',str(ROOT/'gnuplot.mjs')],cwd=folder,check=True)
        for i in range(2,6):
            png = folder/f'grafik{i}.png'
            with Image.open(png) as im:
                im.convert('RGB').save(png.with_suffix('.pdf'),resolution=540,
                    quality=99,subsampling=0,title=f'Gambar {i} - Gnuplot',creator='Gnuplot 6.0.2 (WebAssembly)')
            png.unlink()
    print('Acuan | waktu 5% (s), waktu 1% (s), putaran:',*ringkasan[1][4:])
    print('Lokasi hasil:',folder)
    return ringkasan


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parameter',type=Path,default=ROOT/'parameter.json')
    parser.add_argument('--hasil',type=Path,default=ROOT/'hasil')
    parser.add_argument('--grafik',choices=['auto','gnuplot','wasm','tanpa'],default='auto')
    args = parser.parse_args()
    try:
        jalankan(json.loads(args.parameter.read_text(encoding='utf-8-sig')),args.hasil,args.grafik)
    except ModuleNotFoundError as exc:
        parser.error(f'{exc}. Jalankan python3 -m pip install -r requirements.txt atau gunakan --grafik tanpa.')
    except (OSError,ValueError,KeyError,TypeError,subprocess.CalledProcessError) as exc:
        parser.error(str(exc))
