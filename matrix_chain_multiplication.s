.text
.globl matrix_chain_multiplication
matrix_chain_multiplication:
    # Prologue: save registers
    addi    sp, sp, -64
    sw      ra, 60(sp)
    sw      s0, 56(sp)
    sw      s1, 52(sp)
    sw      s2, 48(sp)
    sw      s3, 44(sp)
    sw      s4, 40(sp)
    sw      s5, 36(sp)
    sw      s6, 32(sp)
    sw      s7, 28(sp)
    sw      s8, 24(sp)
    sw      s9, 20(sp)
    sw      s10,16(sp)
    sw      s11,12(sp)

    # Save args: a0=matrices_ptr, a1=rows_ptr, a2=cols_ptr, a3=n
    mv      s1, a0       # s1 = matrices_ptr
    mv      s2, a1       # s2 = rows_ptr
    mv      s3, a2       # s3 = cols_ptr
    mv      s10, a3      # s10 = n

    beqz    s10, return_null

    # Compute dims array length = n+1
    addi    t0, s10, 1   # t0 = n+1
    slli    t1, t0, 2    # bytes = (n+1)*4
    mv      a0, t1
    call    malloc       # a0 = dims_ptr
    mv      s4, a0       # s4 = dims_ptr

    # dims[0] = rows[0]
    lw      t2, 0(s2)
    sw      t2, 0(s4)
    # Fill dims[1..n] = cols[i-1]
    li      t3, 0        # i=1
fill_dims:
    bge     t3, s10, set_last_dim
    slli    t4, t3, 2    # offset = i*4
    add     t5, s3, t4   # &cols[i]
    lw      t6, 0(t5)
    addi    t4, t4, 4   # &cols[i-1]
    add     s11, s4, t4   # &dims[i]
    sw      t6, 0(s11)
    addi    t3, t3, 1
    j       fill_dims

set_last_dim:
    # Allocate m table: n*n entries *4 bytes
    mv      t0, s10
    mul     t1, t0, t0   # n*n
    slli    t1, t1, 2    # bytes
    mv      a0, t1
    call    malloc       # a0 = m_ptr
    mv      s5, a0       # s5 = m_ptr

    # Allocate s table: same size
    mv      t0, s10
    mul     t1, t0, t0   # n*n
    slli    t1, t1, 2    # bytes
    mv      a0, t1
    call    malloc       # a0 = s_ptr
    mv      s6, a0       # s6 = s_ptr

    # Initialize m[i][i] = 0
    li      t2, 0        # i=0
init_diag:
    bge     t2, s10, dp_compute
    # addr = m_ptr + (i*n+i)*4
    mul     t3, t2, s10
    add     t3, t3, t2   # index = i*n+i
    slli    t3, t3, 2
    add     t4, s5, t3
    sw      zero, 0(t4)
    addi    t2, t2, 1
    j       init_diag

    # DP compute: for l=2..n
dp_compute:
    li      t2, 2        # l=2
l_loop:
    bgt     t2, s10, dp_done
    sub     t3, s10, t2   # t3 = n-l
    li      t4, 0         # i=0
i_loop:
    bgt     t4, t3, next_l
    add     t5, t4, t2
    addi    t5, t5, -1    # j = i+l-1
    # set m[i][j]=INF
    li      t6, 0x3fffffff
    mul     t1, t4, s10
    add     t1, t1, t5    # idx = i*n+j
    slli    t1, t1, 2
    add     a2, s5, t1
    sw      t6, 0(a2)
    # Now for k=i..j-1
    mv      s11, t4       # k=i
k_loop:
    beq     s11, t5, end_k_loop  # if k==j, break
    addi    s9, s11, 1  # k+1
    # load m[i][k]
    mul     t0, t4, s10
    add     t0, t0, s11
    slli    t0, t0, 2
    add     t1, s5, t0
    lw      s7, 0(t1)
    # load m[k+1][j]
    mul     t0, s9, s10
    add     t0, t0, t5
    slli    t0, t0, 2
    add     t1, s5, t0
    lw      s8, 0(t1)
    # load dims[i]
    slli    t0, t4, 2
    add     t1, s4, t0
    lw      t6, 0(t1)
    # load dims[k+1]
    slli    t0, s9, 2
    add     t1, s4, t0
    lw      s9, 0(t1)
    # load dims[j+1]
    addi    t0, t5, 1
    slli    t0, t0, 2
    add     t1, s4, t0
    lw      t0, 0(t1)
    # cost = m[i][k] + m[k+1][j] + dims[i]*dims[k+1]*dims[j+1]
    mul     t6, t6, s9
    mul     t6, t6, t0
    add     t6, t6, s7
    add     t6, t6, s8
    # compare cost < m[i][j]
    lw      t1, 0(a2)
    blt     t6, t1, update_m
    j       cont_k
update_m:
    sw      t6, 0(a2)
    # store k in s table
    mul     t0, t4, s10
    add     t0, t0, t5
    slli    t0, t0, 2
    add     t1, s6, t0
    sw      s11, 0(t1)
cont_k:
    addi    s11, s11, 1
    j       k_loop
end_k_loop:
    addi    t4, t4, 1
    j       i_loop
next_l:
    addi    t2, t2, 1
    j       l_loop
dp_done:
    # Recursive multiply chain
    mv      s8, s1     # matrices_ptr in s8
    mv      s9, s4     # dims_ptr in s9
    mv      s11, s6    # s_ptr in s11
    addi    a1, s10, -1 # j=n-1
    li      a0, 0      # i=0
    jal    compute_chain
    mv      s1, a0     # final result
    # free tables
    #mv      a0, s11
    #call    free
    #mv      a0, s5    # free m_ptr in s5
    #call    free
    #mv      a0, s9
    #call    free
    #mv      a0, s1
    j       epilogue

return_null:
    li      a0, 0
    j       epilogue

#---------------------------------------------------------------------
# _matrix_multiply
#---------------------------------------------------------------------
_matrix_multiply:
    li      t0, 0
loop_i_mul:
    bge     t0, a2, end_i_mul
    li      t1, 0
loop_j_mul:
    bge     t1, a5, end_j_mul
    li      t2, 0
    li      t3, 0
loop_k_mul:
    bge     t3, a3, end_k_mul
    mul     t4, t0, a3
    add     t4, t4, t3
    slli    t4, t4, 2
    add     t4, a1, t4
    lw      t5, 0(t4)
    mul     t4, t3, a5
    add     t4, t4, t1
    slli    t4, t4, 2
    add     t4, a4, t4
    lw      t6, 0(t4)
    mul     t5, t5, t6
    add     t2, t2, t5
    addi    t3, t3, 1
    j       loop_k_mul
end_k_mul:
    mul     t4, t0, a5
    add     t4, t4, t1
    slli    t4, t4, 2
    add     t4, s5, t4
    sw      t2, 0(t4)
    addi    t1, t1, 1
    j       loop_j_mul
end_j_mul:
    addi    t0, t0, 1
    j       loop_i_mul
end_i_mul:
    jr      ra

epilogue:
    lw ra, 60(sp)
    lw s0, 56(sp)
    lw s1, 52(sp)
    lw s2, 48(sp)
    lw s3, 44(sp)
    lw s4, 40(sp)
    lw s5, 36(sp)
    lw s6, 32(sp)
    lw s7, 28(sp)
    lw s8, 24(sp)
    lw s9, 20(sp)
    lw s10,16(sp)
    lw s11,12(sp)
    addi sp, sp, 64
    jr      ra

# ---------------------------------------------------------------------
# compute_chain(i, j)
# a0 = i
# a1 = j
# Uses (incoming):
#   s8  = matrices_ptr    (array of pointers to each base matrix)
#   s9  = dims_ptr        (array dims[0..n])
#   s10 = n               (number of matrices)
#   s11 = s_ptr           (DP “split” indices, size n×n)
# Returns:
#   a0 = pointer to the assembled matrix for chain i..j
# ---------------------------------------------------------------------
.global compute_chain
compute_chain:
    # 1) Prologue: save ra + s-registers
    addi    sp, sp, -64
    sw      ra, 60(sp)
    sw      s7, 56(sp) # s7 is saved here. Its temporary use as k+1 is fine.
    sw      s8, 52(sp)
    sw      s9, 48(sp)
    sw      s10, 44(sp)
    sw      s11, 40(sp)
    sw      s1, 36(sp)
    sw      s2, 32(sp)
    sw      s3, 28(sp)
    sw      s4, 24(sp)
    sw      s5,  20(sp)
    sw      s6,  16(sp)

    # 2) Copy inputs:
    mv      s1, a0      # s1 = i
    mv      s2, a1      # s2 = j

    # 3) if (i == j) -> base_case
    beq     s1, s2, base_case

    # 4) Load k = s_ptr[i][j]:
    mul     t0, s1, s10     # t0 = i * n
    add     t0, t0, s2      # t0 = i*n + j
    slli    t0, t0, 2       # t0 = (i*n + j)*4 (offset in bytes)
    add     t1, s11, t0     # t1 = &s_ptr[i][j]
    lw      s6, 0(t1)       # s6 = k (split index)

    # 5) Recurse left = compute_chain(i, k)
    mv      a0, s1          # a0 = i
    mv      a1, s6          # a1 = k
    jal     compute_chain
    mv      s3, a0          # s3 = left_ptr (result of left recursion)

    # 6) Recurse right = compute_chain(k+1, j)
    addi    t3, s6, 1       # t3 = k+1
    mv      a0, t3          # a0 = k+1
    mv      a1, s2          # a1 = j

    jal     compute_chain
    mv      s4, a0          # s4 = right_ptr (result of right recursion)

    # 7) Load dims[i] -> s7
    slli    t0, s1, 2       # t0 = i * 4
    add     t1, s9, t0      # t1 = &dims[i]
    lw      s7, 0(t1)       # s7 = dims[i] (rows of result)

    # 9) Load dims[j+1] -> s8
    addi    t0, s2, 1       # t0 = j + 1
    slli    t0, t0, 2       # t0 = (j+1)*4 (offset for dims[j+1])
    add     t1, s9, t0      # t1 = &dims[j+1]
    lw      s8, 0(t1)       # s8 = dims[j+1] (cols of result)

    # 10) memory alloc for destination matrix
    mul     t0, s7, s8      # t0 = rows * cols
    slli    a0, t0, 2       # a0 = (rows*cols)*4, size in bytes
    call    malloc
    mv      s5, a0          # s5 = dest_ptr (result of multiplication)

    # 8) Load dims[k+1] -> t5
    # t3 already holds k+1 from previous step.
    addi    t3, s6, 1       # t3 = k+1
    slli    t0, t3, 2       # t0 = (k+1)*4 (offset for dims[k+1])
    add     t1, s9, t0      # t1 = &dims[k+1]
    lw      t5, 0(t1)       # t5 = dims[k+1] (inner dimension)

    # 11) jal _matrix_multiply(...)
    mv      a1, s3          # a1 = left_ptr
    mv      a2, s7          # a2 = rows (dims[i])
    mv      a3, t5          # a3 = inner (dims[k+1])
    mv      a4, s4          # a4 = right_ptr
    mv      a5, s8          # a5 = cols (dims[j+1])
    jal     _matrix_multiply

    #slli    t0, s1, 2          # t0 = i * 4
    #add     t1, s8, t0         # t1 = &matrices_ptr[i]
    #lw      t2, 0(t1)          # t2 = matrices_ptr[i]

    beq     s1, s6, skip_free_left
    #beq     s3, t2, skip_free_left
    
    mv      a0, s3
    call    free
skip_free_left:

    # 13) free(right_ptr) only if it was a dynamically allocated intermediate matrix
    addi    t3, s6, 1           # t3 = k+1
    #slli    t0, t3, 2           # t0 = (k+1)*4
    #add     t1, s8, t0          # t1 = &matrices_ptr[k+1]
    #lw      t2, 0(t1)           # t2 = matrices_ptr[k+1]
    beq     t3, s2, skip_free_right

    #beq     s4, t2, skip_free_right # if right_ptr == matrices_ptr[k+1], don't free
    
    # If it's not matrices_ptr[k+1], then it must be an intermediate result
    mv      a0, s4
    call    free
skip_free_right:

    # 14) return dest_ptr in a0
    mv      a0, s5
    j compute_epilogue

base_case:
    # if i == j, return matrices_ptr[i]
    slli    t0, s1, 2       # t0 = i * 4
    add     t1, s8, t0      # t1 = &matrices_ptr[i]
    lw      a0, 0(t1)       # a0 = matrices_ptr[i]
    j compute_epilogue

compute_epilogue:
    # Epilogue: restore registers and return
    lw      ra, 60(sp)
    lw      s7, 56(sp)
    lw      s8, 52(sp)
    lw      s9, 48(sp)
    lw      s10, 44(sp)
    lw      s11, 40(sp)
    lw      s1, 36(sp)
    lw      s2, 32(sp)
    lw      s3, 28(sp)
    lw      s4, 24(sp)
    lw      s5, 20(sp)
    lw      s6, 16(sp)
    addi    sp, sp, 64
    jr      ra