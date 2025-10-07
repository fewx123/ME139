# Denavit-Hartenberg Transformation Matrix

## General Form

The transformation from frame $i-1$ to frame $i$ using standard DH parameters:

$$^{i-1}T_i = \begin{bmatrix} \cos\theta_i & -\sin\theta_i \cos\alpha_i & \sin\theta_i \sin\alpha_i & a_i \cos\theta_i \\ \sin\theta_i & \cos\theta_i \cos\alpha_i & -\cos\theta_i \sin\alpha_i & a_i \sin\theta_i \\ 0 & \sin\alpha_i & \cos\alpha_i & d_i \\ 0 & 0 & 0 & 1 \end{bmatrix}$$

## DH Parameters

- **$\theta_i$**: Joint angle (rotation about $Z_{i-1}$ axis)
- **$d_i$**: Link offset (translation along $Z_{i-1}$ axis)
- **$a_i$**: Link length (translation along $X_i$ axis)
- **$\alpha_i$**: Link twist (rotation about $X_i$ axis)

## Step-by-Step Construction

The transformation can be constructed as a product of four basic transformations:

$$^{i-1}T_i = Rot(Z_{i-1}, \theta_i) \times Trans(Z_{i-1}, d_i) \times Trans(X_i, a_i) \times Rot(X_i, \alpha_i)$$

### Individual Transformation Matrices

**1. Rotation about Z by $\theta_i$:**

$$Rot(Z, \theta_i) = \begin{bmatrix} \cos\theta_i & -\sin\theta_i & 0 & 0 \\ \sin\theta_i & \cos\theta_i & 0 & 0 \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \end{bmatrix}$$

**2. Translation along Z by $d_i$:**

$$Trans(Z, d_i) = \begin{bmatrix} 1 & 0 & 0 & 0 \\ 0 & 1 & 0 & 0 \\ 0 & 0 & 1 & d_i \\ 0 & 0 & 0 & 1 \end{bmatrix}$$

**3. Translation along X by $a_i$:**

$$Trans(X, a_i) = \begin{bmatrix} 1 & 0 & 0 & a_i \\ 0 & 1 & 0 & 0 \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \end{bmatrix}$$

**4. Rotation about X by $\alpha_i$:**

$$Rot(X, \alpha_i) = \begin{bmatrix} 1 & 0 & 0 & 0 \\ 0 & \cos\alpha_i & -\sin\alpha_i & 0 \\ 0 & \sin\alpha_i & \cos\alpha_i & 0 \\ 0 & 0 & 0 & 1 \end{bmatrix}$$

## Interpretation

The resulting $4 \times 4$ homogeneous transformation matrix has the structure:

$$^{i-1}T_i = \begin{bmatrix} ^{i-1}R_i & ^{i-1}P_i \\ 0 & 1 \end{bmatrix}$$

Where:
- **$^{i-1}R_i$**: $3 \times 3$ rotation matrix (orientation of frame $i$ relative to frame $i-1$)
- **$^{i-1}P_i$**: $3 \times 1$ position vector (position of origin of frame $i$ relative to frame $i-1$)

## Complete Chain

To find the transformation from base frame 0 to frame $n$:

${}^0T_n = {}^0T_1 \cdot {}^1T_2 \cdot {}^2T_3 \cdot \ldots \cdot {}^{n-1}T_n$

---

# Generalized Homogeneous Transformation

## Full 3D Transformation (X, Y, Z Translation + Rotation)

For a completely general transformation including translations along all three axes and rotations about all three axes:

$T = Trans(X, d_x) \times Trans(Y, d_y) \times Trans(Z, d_z) \times Rot(Z, \gamma) \times Rot(Y, \beta) \times Rot(X, \alpha)$

Or equivalently, the combined form:

$T = \begin{bmatrix} R_{3\times3} & \mathbf{d} \\ \mathbf{0}^T & 1 \end{bmatrix}$

Where:
- **$R_{3\times3}$**: Combined rotation matrix (function of $\alpha$, $\beta$, $\gamma$)
- **$\mathbf{d} = [d_x, d_y, d_z]^T$**: Translation vector

## Individual Transformation Matrices

**Translation along X by $d_x$:**

$Trans(X, d_x) = \begin{bmatrix} 1 & 0 & 0 & d_x \\ 0 & 1 & 0 & 0 \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \end{bmatrix}$

**Translation along Y by $d_y$:**

$Trans(Y, d_y) = \begin{bmatrix} 1 & 0 & 0 & 0 \\ 0 & 1 & 0 & d_y \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \end{bmatrix}$

**Translation along Z by $d_z$:**

$Trans(Z, d_z) = \begin{bmatrix} 1 & 0 & 0 & 0 \\ 0 & 1 & 0 & 0 \\ 0 & 0 & 1 & d_z \\ 0 & 0 & 0 & 1 \end{bmatrix}$

**Rotation about X by $\alpha$ (Roll):**

$Rot(X, \alpha) = \begin{bmatrix} 1 & 0 & 0 & 0 \\ 0 & \cos\alpha & -\sin\alpha & 0 \\ 0 & \sin\alpha & \cos\alpha & 0 \\ 0 & 0 & 0 & 1 \end{bmatrix}$

**Rotation about Y by $\beta$ (Pitch):**

$Rot(Y, \beta) = \begin{bmatrix} \cos\beta & 0 & \sin\beta & 0 \\ 0 & 1 & 0 & 0 \\ -\sin\beta & 0 & \cos\beta & 0 \\ 0 & 0 & 0 & 1 \end{bmatrix}$

**Rotation about Z by $\gamma$ (Yaw):**

$Rot(Z, \gamma) = \begin{bmatrix} \cos\gamma & -\sin\gamma & 0 & 0 \\ \sin\gamma & \cos\gamma & 0 & 0 \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \end{bmatrix}$

## Combined Rotation Matrix (ZYX Euler Angles)

When multiplying $Rot(Z, \gamma) \times Rot(Y, \beta) \times Rot(X, \alpha)$:

$R = \begin{bmatrix} c_\gamma c_\beta & c_\gamma s_\beta s_\alpha - s_\gamma c_\alpha & c_\gamma s_\beta c_\alpha + s_\gamma s_\alpha \\ s_\gamma c_\beta & s_\gamma s_\beta s_\alpha + c_\gamma c_\alpha & s_\gamma s_\beta c_\alpha - c_\gamma s_\alpha \\ -s_\beta & c_\beta s_\alpha & c_\beta c_\alpha \end{bmatrix}$

Where: $c_\theta = \cos\theta$ and $s_\theta = \sin\theta$

## General Homogeneous Transformation Matrix

$T_{general} = \begin{bmatrix} c_\gamma c_\beta & c_\gamma s_\beta s_\alpha - s_\gamma c_\alpha & c_\gamma s_\beta c_\alpha + s_\gamma s_\alpha & d_x \\ s_\gamma c_\beta & s_\gamma s_\beta s_\alpha + c_\gamma c_\alpha & s_\gamma s_\beta c_\alpha - c_\gamma s_\alpha & d_y \\ -s_\beta & c_\beta s_\alpha & c_\beta c_\alpha & d_z \\ 0 & 0 & 0 & 1 \end{bmatrix}$

## Note on Rotation Order

The order of rotations matters! Different rotation sequences (e.g., XYZ, ZYX, ZXZ) produce different results. The example above uses ZYX Euler angles (common in robotics). Choose the sequence that matches your application.