# Interactive-Frustratometer
Interfaces between the Python Frustratometer and molecular visualization tools. At the moment, this includes only VMD, but I hope to add others in the future.

## VMD
`interactive_frustratometry.py` combines the frustration calculation and VMD
event handling in one script. With VMD 2.0.1's embedded Python API, it uses VMD callbacks
to follow the top molecule and update the frustratogram when its coordinates
change. No Tcl script or Python subprocess/pipe is required.

Use a VMD 2.0.1 build with embedded Python support and the Python packages
required by the Frustratometer (`numpy`, `numba`, `MDAnalysis`, and `frustratometer`)
available to that interpreter. Load the structure and trajectory in VMD, then
run the script in VMD's Python console:

```python
exec(open("interactive_frustratometry.py").read())
```

Only the top molecule is visualized. Changing the top molecule initializes a
new calculation; switching conformers updates the lines in response to VMD's
frame and display callbacks. Coordinate reads use VMD's `vmdnumpy` module, so
the VMD build must include NumPy support. Its timestep array is a view into
VMD-owned coordinates; the script only reads from it. The calculation settings
and contact thresholds can be adjusted in `interactive_frustratometry.py`.

## AI Use Disclosure
These scripts are under active development, though I hope to finalize them soon. The development of these scripts has been aided by a large language model (LLM). I am thoroughly reviewing, documenting, and testing all code, including the portions written by me and the portions written by the LLM.

## Acknowledgement
I would like to thank Steven Luo and Seonghui Kim for using/testing draft versions of these scripts.

## See Also
- I haven't tried it, but you may also be interested in [frustrapy](https://github.com/engelberger/frustrapy/tree/main)
