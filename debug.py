import numpy as np
from scipy.spatial.transform import Rotation as R
import supportFuncs as sF

def quaternion_conjugate(q):
    return np.array([q[0], -q[1], -q[2], -q[3]])

def quaternion_multiply(q1, q2):
    w0, x0, y0, z0 = q1
    w1, x1, y1, z1 = q2
    return np.array([
        w0*w1 - x0*x1 - y0*y1 - z0*z1,
        w0*x1 + x0*w1 + y0*z1 - z0*y1,
        w0*y1 - x0*z1 + y0*w1 + z0*x1,
        w0*z1 + x0*y1 - y0*x1 + z0*w1
    ])

def quaternion_to_rotation_vector(q_err):
    # Convert quaternion error to axis-angle rotation vector
    rot = R.from_quat([q_err[1], q_err[2], q_err[3], q_err[0]])
    return rot.as_rotvec()

def quaternion_derivative(q, omega):
    x, y, z, w = q
    wx, wy, wz = omega
    dqdt = 0.5 * np.array([
         w * wx + y * wz - z * wy,
         w * wy - x * wz + z * wx,
         w * wz + x * wy - y * wx,
         -x * wx - y * wy - z * wz,
    ])
    return dqdt

def threeAxisController(q_current, q_desired, w_current, Kp, Kd):
    """
    :param q_current: Current orientation quaternion [w, x, y, z]
    :param q_desired: Desired orientation quaternion [w, x, y, z]
    :param w_current: Current angular velocity [wx, wy, wz]
    :param Kp: Proportional gain (scalar or 3D vector)
    :param Kd: Derivative gain (scalar or 3D vector)
    :return: Torque vector [τx, τy, τz]
    """
    # Error quaternion: q_err = q_d * q_conj
    q_err = quaternion_multiply(q_desired, quaternion_conjugate(q_current))
    
    # Ensure shortest rotation
    if q_err[0] < 0:
        q_err *= -1

    # Convert error quaternion to rotation vector
    if np.linalg.norm(q_err) <= 0.00001:
        q_err = np.array([1,0,0,0])
    q_err = q_err/np.linalg.norm(q_err)
    rot_vec = quaternion_to_rotation_vector(q_err)
    theta = np.arccos(q_err[0])*2
    axis = q_err[0:3]/np.linalg.norm(q_err[0:3])
    # PD Control Law
    torque = -Kp * rot_vec - Kd * w_current
    return torque