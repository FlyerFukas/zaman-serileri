"""Python projelerinden zamanserileri paketini çağırma (inst/cli.R JSON köprüsü).

Kullanım:  py ornekler/python_kopru.py
Rscript yolu ortam değişkeni RSCRIPT ile değiştirilebilir.
"""
import json
import os
import random
import subprocess
import sys
from pathlib import Path

RSCRIPT = os.environ.get("RSCRIPT", r"C:\Program Files\R\R-4.5.2\bin\Rscript.exe")
CLI = Path(__file__).resolve().parent.parent / "inst" / "cli.R"


def zamanserisi(islem: str, **argumanlar) -> dict:
    """cli.R'a JSON gönderir, sonuç sözlüğünü döndürür; R tarafı hata verirse RuntimeError.

    Seri y = [..]; frekans (12 aylık, 4 çeyreklik) ve baslangic = [yıl, dönem] verilirse dönem etiketleri üretilir.
    """
    girdi = {"islem": islem, "argumanlar": argumanlar}
    sonuc = subprocess.run([RSCRIPT, str(CLI), "-"], input=json.dumps(girdi, ensure_ascii=False).encode("utf-8"),
                           capture_output=True, timeout=300)
    cikti = json.loads(sonuc.stdout.decode("utf-8"))
    if sonuc.returncode != 0 or "hata" in cikti:
        raise RuntimeError(cikti.get("hata", sonuc.stderr.decode("utf-8", "replace")))
    return cikti


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    random.seed(3)
    # Uydurma aylık harcama: trent + aralık zirvesi + gürültü.
    harcama = [9000 + 40 * t + (2500 if t % 12 == 11 else 0) + random.gauss(0, 300) for t in range(48)]

    m = zamanserisi("mevsim_kuklasi", y=harcama, frekans=12, baslangic=[2022, 1], trent=True)
    print("Mevsimsellik F:", round(m["deger"], 2), "p:", m["p"])
    print(m["yorum"])

    w = zamanserisi("ussel_duzlestirme", y=harcama, frekans=12, baslangic=[2022, 1], yontem="winters", h=3)
    print("Winters katsayıları:", w["deger"])
    print("3 aylık öngörü:", [round(r["ongoru"]) for r in w["ek"]["ongoru"]])

    # Uydurma regresyon: hatası AR(1) olan satış ~ reklam.
    x = [20 + 0.5 * t + random.gauss(0, 1) for t in range(40)]
    e = [0.0]
    for _ in range(39):
        e.append(0.7 * e[-1] + random.gauss(0, 2))
    y = [10 + 2 * xi + ei for xi, ei in zip(x, e)]
    dw = zamanserisi("durbin_watson", y=y, x=x)
    print(dw["yorum"])
    o = zamanserisi("ar1_ongoru", y=y, x=x, x_gelecek=[x[-1] + 0.5, x[-1] + 1.0], yontem="ml")
    print("Öngörü:", [round(v, 1) for v in o["deger"]])
