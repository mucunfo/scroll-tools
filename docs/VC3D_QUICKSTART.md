# From nothing to one of our sheets open in VC3D, in 10 minutes

For someone who annotates scrolls in VC3D. You open the scan of PHerc0814 and lay winding 64 of our mesh over it. Nothing is computed, and Python is not needed.

We followed these steps in a new folder and with new settings, with VC3D 54e1f07 of 25 December 2026 already built: under 4 minutes from the first start to the last step, 0.6 GB of the scan downloaded, on a fast line. We could not try the ready-made packages of step 1; older versions of VC3D may have other menus.

**1. VC3D.** Take the package for your system from the [releases of villa](https://github.com/ScrollPrize/villa/releases), or use the VC3D you have. On Linux: `chmod +x VC3D-*.AppImage`, then `./VC3D-*.AppImage VC3D`.

**2. The mesh.** 82 windings; the whole repository is about 220 MB on disk:

```bash
git clone --depth 1 https://github.com/mucunfo/scroll-tools
```

**3. The scan.** The *Open Data Catalog* comes up by itself on the first start; later it is under *File > Open Data Catalog...*.

1. Type `0814` in the filter and click `PHerc0814`.
2. *Create Project...*, tick only the volume `20250804134230`, *Create and Open*. (Not `20261223201937`, a newer reconstruction with the same voxel size: the mesh was made on the first one.)
3. The first time, VC3D asks for a user name, which it writes on your edits. Any name will do.

The scan is streamed: only what you look at is downloaded.

**4. The sheet.** *File > Stores > Import from Folder...*

1. Kind: *tifxyz surfaces*.
2. Folder: `scroll-tools/restack/ready/PHerc0814/w064`, with its full path. The folder above it, `PHerc0814`, brings all 82 windings.
3. *New*, next to *UUID namespace*.
4. *Bind to the active volume* ticked, *Scale* `1`, *OK*. The bar at the bottom says *Imported 1 surface(s)*. (VC3D once closed by itself during an import of 55 sheets, from its own progress window; after a new start the same import went through.)

**5. Look.**

1. *Volume Package*, in the bar at the bottom: scroll to the end of the list, past the 19 published segments, and click `w064` (26.3 cm²). The sheet is drawn on the left in a few seconds. Click *Volume Package* again to close the list.
2. Ctrl+click a place on the sheet. The slices on the right go there, and the sheet is a line on the papyrus.
3. Zoom in with the wheel over the blue circle of a slice, until you see single layers. The line is thin: *Viewer Controls* makes it thicker.

The same steps open the 450 sheets of [`sheets/ready`](../sheets/ready) and those that `sheets/` writes (the folder `OUT/sheets`), each on the volume named in its `meta.json`; see [`sheets/`](../sheets/README.md#open-the-sheets-in-vc3d). To lay ink over a sheet, see [`ink/`](../ink/README.md#the-ink-in-vc3d).
