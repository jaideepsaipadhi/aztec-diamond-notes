import numpy as np, pickle
from abs_curve_setup import cv, holes, kf
from abs_abel import integrate, newton_z
from gen_curve import oval_divisor_images
kT=lambda z,w: kf(z,w).T
out,info=oval_divisor_images(cv,holes,kT,[0,1],N=512)
import abs_run as R
