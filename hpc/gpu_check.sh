# Sourced by the GPU jobs, after RUN is defined. Cycles falls back to the CPU without an error, and RENDER_DEVICE is
# only printed at the end of a render, so stop the job here if Blender sees no GPU.
PROBE="
import bpy
p = bpy.context.preferences.addons['cycles'].preferences
for kind in ('OPTIX', 'CUDA'):
    try:
        p.compute_device_type = kind
    except TypeError:    # this backend is not offered here
        continue
    p.get_devices()
    names = [d.name for d in p.devices if d.type == kind]
    if names:
        print('GPU_CHECK', kind, names)
        break
"
GPU="$(RUN blender -b --factory-startup --python-expr "$PROBE" | grep '^GPU_CHECK ' || true)"
[ -n "$GPU" ] || { echo "Blender finds no OPTIX or CUDA device on $(hostname): not rendering on the CPU"; exit 1; }
echo "$GPU"
