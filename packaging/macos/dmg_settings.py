# dmgbuild settings for the ursoUMAP installer window (used by build_app.sh).
#   dmgbuild -s packaging/macos/dmg_settings.py -D app=dist/app/ursoUMAP.app "ursoUMAP 0.1.2" dist/ursoUMAP.dmg
# The window shows dmg-background.png (dmg-background@2x.png on Retina screens): the bear, and an arrow
# from the app icon (left) to the Applications folder (right).
import os.path

app = defines.get("app", "dist/app/ursoUMAP.app")  # noqa: F821  (dmgbuild provides `defines`)
here = defines.get("here", "packaging/macos")  # noqa: F821
appname = os.path.basename(app)

format = "UDZO"
filesystem = "HFS+"
size = None
files = [app]
symlinks = {"Applications": "/Applications"}
hide_extensions = [appname]
icon_locations = {appname: (170, 196), "Applications": (490, 196)}

# Icon of the mounted "ursoUMAP x.y.z" disk (on the Desktop and in the Finder sidebar): the ursoUMAP app icon.
_icns = os.path.join(here, "ursoUMAP.icns")
if os.path.exists(_icns):
    icon = _icns

background = defines.get("background", os.path.join(here, "dmg-background.png"))  # noqa: F821
window_rect = ((200, 160), (660, 388))  # 360 px picture + the title bar; the caption stays visible even if Finder shows its status bar
default_view = "icon-view"
show_status_bar = False
show_tab_view = False
show_toolbar = False
show_pathbar = False
show_sidebar = False
icon_size = 100
text_size = 13
arrange_by = None
