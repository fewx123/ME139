# Assignment 3, ME239-ME139

## Problem Description

Consider Figure on the next page where a humanoid robot is walking on a treadmill. The coordinate frame $X_0Y_0Z_0$ is secured to the humanoid robot trunk. Assume each leg of this humanoid has 5 degrees of freedom: three at the hip, one at the knee and one at the ankle.

### Kinematic Chain Diagram Description

Test: $a\times b$

Let $Z_0$ and $X_0$ be the base torso coordinates where $Z_0$ is down to the floor and $X_0$ is forward (and $Y_0$ would be to the humanoid's right side for RHR convention).

The provided diagram illustrates the Denavit-Hartenberg (DH) kinematic chain from the torso down through one leg to the ankle/foot. The structure is as follows:

**From Torso to Hip:**
- Starts at the **TORSO** (trunk reference frame)
- $Z_1$ axis represents **HIP ROTATION** (yaw axis, pointing upward/out of page)
- $X_1$ axis extends from this joint (shown in red)
- $D_1$ offset connects to the next joint

**Hip Complex:**
- $Z_2$ axis with offset $D_2$ represents hip abduction/adduction (lateral movement)
- $Z_3$ axis represents hip flexion/extension (forward/backward swing)
- $X_3$ axis extends along the femur direction

**Femur (Thigh):**
- Link length $D_3$ (46 cm) extends along the femur
- $Z_4$ axis at the knee represents knee flexion/extension
- $X_4$ axis extends along the tibia direction

**Tibia (Shank):**
- Link length $D_4$ (45 cm) extends along the tibia
- $Z_5$ axis at the ankle represents ankle plantar/dorsiflexion
- Double perpendicular marks (⊥) indicate joint locations

**Foot:**
- Link length $D_5$ (9.4 cm) extends ankle to heel to points A & B
- Link length $D_6$ (27 cm) extends heel to toe orthogonal to $D_5$ from point A to B
- **A & B** represent heel strike and toe-off points respectively

The diagram shows the sequential linkage with each $Z_n$ axis representing a joint rotation axis, each $X_n$ axis following the DH convention (perpendicular to consecutive Z axes), and each $D_n$ representing the link offset or length between consecutive joints.

### Degrees of Freedom

A diagram shows these degrees of freedom where:

- $Z_1$ represents the leg rotation at the hip joint
- $Z_2$ represents the leg abduction and adduction at the hip joint
- $Z_3$ represents the leg flexion and extension at the hip joint
- $Z_4$ represents the knee flexion and extension
- $Z_5$ represents the ankle flexion and extension

### Link Lengths

- $D_3$ represents the femur length
- $D_4$ represents the tibia length

### Given Parameters

The hip has three degrees of freedom $Z_1$, $Z_2$ and $Z_3$.

**Dimensions:**
- $D_2 = 2$ cm
- $D_3 = 46$ cm
- $D_4 = 45$ cm
- $D_5 = 9.4$ cm
- $D_6 = 27$ cm (From Anthropometric Relations)

The rotational angles along $Z_3$, $Z_4$ and $Z_5$, during normal walking were given in assignment 1.

## Questions

### 1) Homogeneous Transformation - Point A (Heel Strike)

Write a HD transformation matrix to represent the coordinates of point A on the ankle in frame $X_0Y_0Z_0$ (The heel strike point).

### 2) Homogeneous Transformation - Point B (Toe Off)

Write a HD transformation matrix to represent the coordinates of point B in frame $X_0Y_0Z_0$ (The toe off point).

### 3) Simplified Sagittal Plane Analysis

Assume the rotation about $Z_1 = Z_2 = D_1 = D_2 = 0$. Simplify the HD transformation matrices above to represent the coordinates of the ankle and toes in frame $X_0Z_0$ (Sagittal Plane).

### 4) Time-Based Trajectory Plot

Based on the hip angle, knee angle and ankle angle (from the first homework), plot the locations of point A and B as functions of time.

### 5) Coordinate Plot in Sagittal Plane

Plot coordinates of the ankle and the toes (A and B) in $X_0Z_0$ frame.

### 6) Maximum Ankle Height

What is the maximum height between the ankle (point A) from the ground during the swing phase?

### 7) Modified Knee Flexion

Increase the maximum height between the ankle and the ground (derived in question 6) by 15%. This can be done by modifying the knee flexion during the swing phase. Adjust the knee data to get this 15% increase approximately.

## Anthropometric Relationships

- Femur Length = 0.25 × Height
- Tibia Length = 0.25 × Height
- Foot Length = 0.15 × Height

## Reference Frame Diagram

The coordinate system shows:
- $X_0$ axis (horizontal)
- $Z_0$ axis (vertical)
- Point A (ankle/heel strike point)
- Point B (toe off point)
- Distance $D_5$ (foot length parameter)
- Distance $D_6$ (additional reference)