"""Offline audit tools for the e945c4c Windows build. Use Python 3.12.

Run escritorio.py Resultado_BESLE.zip to check a Windows 11 x64 desktop
result. Only use --servidor to review a Server 2022 rehearsal. Neither
command runs BESLE or installs software.

The other commands use the archived data. Set BESLE_AUDIT_DIR to a working
copy of the extracted BESLE_Fase5_Evidencias_e945c4c archive containing
datos, registro, General and tablas. Keep private records outside the repo.
Run pruebas_escritorio.py -v to test the verifier against the rehearsal.

The numerical checks require NumPy and may replace files under tablas.
general.py and aceptacion.py take the P3 archive path as their first argument.
estado.py checks consistency with the archived baseline and repository
source files. Its exit code only covers consistency, not release approval.
"""
import os
from pathlib import Path

DATA = Path(os.environ.get("BESLE_AUDIT_DIR", Path.cwd())).expanduser().resolve()

# Independent of the input ZIP. Pinned to the installer from run 50698566024.
PACKAGE = {
    "commit": "e945c4c1062c01dccfafc5e0026174921086b386",
    "binary": "DBA4A758BD52A024D31B3308F9FFCD8D0A27E0FAED32BF85B1A7CAFD813E269D",
    "launcher": "762D448BC3A8B5B63AAE3C7ECB227358AC3E9D571196922E11A4C5FD4C1A29FF",
    "installer": "0A6220AF0BF9E9D20009ABDB18EB40927D16F657D9FA4889F51A9B6A9951B64B"
}
