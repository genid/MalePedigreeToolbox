# -*- mode: python ; coding: utf-8 -*-


import os
import nicegui

block_cipher = None
# the GUI needs NiceGUI's web assets next to the executable
NICEGUI_DATA = (os.path.dirname(nicegui.__file__), 'nicegui')


a = Analysis(['main_gui.py'],
             pathex=['..'],
             binaries=[],
             datas=[('../Graphviz', 'Graphviz'), NICEGUI_DATA, ('assets', 'MalePedigreeToolbox/gui/assets'), ('../default_panels', 'MalePedigreeToolbox/default_panels')],
             hiddenimports=["sklearn.neighbors._partition_nodes"],
             hookspath=[],
             hooksconfig={},
             runtime_hooks=[],
             excludes=[],
             win_no_prefer_redirects=False,
             win_private_assemblies=False,
             cipher=block_cipher,
             noarchive=False)
pyz = PYZ(a.pure, a.zipped_data,
             cipher=block_cipher)

exe = EXE(pyz,
          a.scripts,
          a.binaries,
          a.zipfiles,
          a.datas,  
          [],
          name='main',
          icon='assets/icon.ico',
          debug=False,
          bootloader_ignore_signals=False,
          strip=False,
          upx=True,
          upx_exclude=[],
          runtime_tmpdir=None,
          console=True,
          disable_windowed_traceback=False,
          target_arch=None,
          codesign_identity=None,
          entitlements_file=None )
