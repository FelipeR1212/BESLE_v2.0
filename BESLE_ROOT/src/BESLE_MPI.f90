! MS-MPI uses default INTEGER counts and byte-limited messages. Rebase
! displacements for EACH window, even when every *individual* block fits.
! The global layout is in elements (never bytes), with zero-based offsets.
module BESLE_MPI
    use mpi
    implicit none
    private
    integer(8), parameter, public :: chunk_entries = 67108864_8  ! <= 512 MiB
    public :: column_transfer, gather_vector, broadcast_buffer, scatter_mesh_column, window_layout
    interface gather_vector
        module procedure gather_integer, gather_real
    end interface
    interface broadcast_buffer
        module procedure broadcast_matrix, broadcast_real, broadcast_integer
    end interface
contains
    ! Intersection of each rank's interval with [base, base+width).
    ! Empty ranks must still participate, with a legal buffer and displacement.
    pure subroutine window_layout(offset, base, width, count, shift)
        integer(8), intent(in) :: offset(0:), base, width
        integer, intent(out) :: count(:), shift(:)
        integer(8) :: lo, hi
        integer :: k
        do k=1,size(count)
            lo = max(base,offset(k-1))
            hi = min(base+width,offset(k))
            count(k) = int(max(0_8,hi-lo))
            shift(k) = int(merge(lo-base,0_8,hi>lo))
        end do
    end subroutine

    subroutine packed_layout(n, comm, rank, offset)
        integer(8), intent(in) :: n
        integer, intent(in) :: comm
        integer, intent(out) :: rank
        integer(8), allocatable, intent(out) :: offset(:)
        integer :: k, np, err
        call MPI_Comm_rank(comm,rank,err)
        call MPI_Comm_size(comm,np,err)
        allocate(offset(0:np))
        offset(0) = 0
        call MPI_Allgather(n,1,MPI_INTEGER8,offset(1:),1,MPI_INTEGER8,comm,err)
        do k=1,np
            offset(k) = offset(k-1)+offset(k)
        end do
    end subroutine

    subroutine exchange_real(local,whole,offset,rank,comm,collect)
        real(8), contiguous :: local(:), whole(:)
        integer(8), intent(in) :: offset(0:)
        integer, intent(in) :: rank,comm
        logical, intent(in) :: collect
        integer :: counts(ubound(offset,1)), shifts(ubound(offset,1)), err, n
        integer(8) :: base, width, total, loc, pos, length
        total = offset(ubound(offset,1))
        if (size(local,kind=8)/=offset(rank+1)-offset(rank)) error stop 'MPI local block extent mismatch'
        if (rank==0 .and. size(whole,kind=8)/=total) error stop 'MPI assembled block extent mismatch'
        do base=0_8,total-1,chunk_entries
            width = min(chunk_entries,total-base)
            call window_layout(offset,base,width,counts,shifts)
            n = counts(rank+1)
            loc = merge(max(0_8,base-offset(rank)),0_8,n>0)
            pos = merge(base,0_8,rank==0)
            length = merge(width,1_8,rank==0)
            if (collect) then
                call MPI_Gatherv(local(loc+1:loc+n),n,MPI_DOUBLE_PRECISION,whole(pos+1:pos+length), &
                                 counts,shifts,MPI_DOUBLE_PRECISION,0,comm,err)
            else
                call MPI_Scatterv(whole(pos+1:pos+length),counts,shifts,MPI_DOUBLE_PRECISION, &
                                  local(loc+1:loc+n),n,MPI_DOUBLE_PRECISION,0,comm,err)
            end if
        end do
    end subroutine

    subroutine column_transfer(local,whole,columns,first,rank,comm,collect)
        real(8), allocatable, target :: local(:,:), whole(:,:)
        integer, intent(in) :: columns(:), first(:), rank, comm
        logical, intent(in) :: collect
        real(8), pointer, contiguous :: part(:), all_values(:)
        real(8), target :: ignored(1)
        integer(8) :: offset(0:size(columns)), rows
        integer :: k
        rows = size(local,1,kind=8)
        offset(0) = 0
        do k=1,size(columns)
            if (first(k)*rows/=offset(k-1) .or. columns(k)<0) error stop 'Non-contiguous column partition'
            offset(k) = offset(k-1)+columns(k)*rows
        end do
        part(1:size(local,kind=8)) => local
        if (rank==0) then
            if (size(whole,1,kind=8)/=rows) error stop 'Wrong row count at MPI root'
            all_values(1:size(whole,kind=8)) => whole
        else
            all_values => ignored
        end if
        call exchange_real(part,all_values,offset,rank,comm,collect)
    end subroutine

    subroutine gather_real(local,whole,comm)
        real(8), contiguous :: local(:)
        real(8), allocatable, intent(out) :: whole(:)
        integer, intent(in) :: comm
        integer(8), allocatable :: offset(:)
        integer :: rank
        call packed_layout(size(local,kind=8),comm,rank,offset)
        allocate(whole(merge(offset(ubound(offset,1)),1_8,rank==0)))
        call exchange_real(local,whole,offset,rank,comm,.true.)
    end subroutine

    subroutine exchange_integer(local,whole,offset,rank,comm,collect)
        integer, contiguous :: local(:), whole(:)
        integer(8), intent(in) :: offset(0:)
        integer, intent(in) :: rank,comm
        logical, intent(in) :: collect
        integer :: counts(ubound(offset,1)), shifts(ubound(offset,1)), err, n
        integer(8) :: base, width, total, loc, pos, length
        total = offset(ubound(offset,1))
        if (size(local,kind=8)/=offset(rank+1)-offset(rank)) error stop 'MPI local index extent mismatch'
        if (rank==0 .and. size(whole,kind=8)/=total) error stop 'MPI assembled index extent mismatch'
        do base=0_8,total-1,chunk_entries
            width = min(chunk_entries,total-base)
            call window_layout(offset,base,width,counts,shifts)
            n = counts(rank+1)
            loc = merge(max(0_8,base-offset(rank)),0_8,n>0)
            pos = merge(base,0_8,rank==0)
            length = merge(width,1_8,rank==0)
            if (collect) then
                call MPI_Gatherv(local(loc+1:loc+n),n,MPI_INTEGER,whole(pos+1:pos+length), &
                                 counts,shifts,MPI_INTEGER,0,comm,err)
            else
                call MPI_Scatterv(whole(pos+1:pos+length),counts,shifts,MPI_INTEGER, &
                                  local(loc+1:loc+n),n,MPI_INTEGER,0,comm,err)
            end if
        end do
    end subroutine

    subroutine gather_integer(local,whole,comm)
        integer, contiguous :: local(:)
        integer, allocatable, intent(out) :: whole(:)
        integer, intent(in) :: comm
        integer(8), allocatable :: offset(:)
        integer :: rank
        call packed_layout(size(local,kind=8),comm,rank,offset)
        allocate(whole(merge(offset(ubound(offset,1)),1_8,rank==0)))
        call exchange_integer(local,whole,offset,rank,comm,.true.)
    end subroutine

    subroutine scatter_mesh_column(table,column,local,counts,first,rank,comm)
        integer, allocatable :: table(:,:)
        integer, contiguous :: local(:)
        integer, intent(in) :: column,counts(:),first(:),rank,comm
        integer :: ignored(1)
        integer(8) :: offset(0:size(counts))
        offset(0:size(counts)-1) = first
        offset(size(counts)) = offset(size(counts)-1)+counts(size(counts))
        if (rank==0) then
            call exchange_integer(local,table(:,column),offset,rank,comm,.false.)
        else
            call exchange_integer(local,ignored,offset,rank,comm,.false.)
        end if
    end subroutine

    subroutine broadcast_matrix(a,comm)
        real(8), contiguous, target :: a(:,:)
        integer, intent(in) :: comm
        real(8), contiguous, pointer :: flat(:)
        flat(1:size(a,kind=8)) => a
        call broadcast_real(flat,comm)
    end subroutine

    subroutine broadcast_real(a,comm)
        real(8), contiguous :: a(:)
        integer, intent(in) :: comm
        integer(8) :: base, width
        integer :: err
        do base=0_8,size(a,kind=8)-1,chunk_entries
            width = min(chunk_entries,size(a,kind=8)-base)
            call MPI_Bcast(a(base+1:base+width),int(width),MPI_DOUBLE_PRECISION,0,comm,err)
        end do
    end subroutine

    subroutine broadcast_integer(a,comm)
        integer, contiguous :: a(:)
        integer, intent(in) :: comm
        integer(8) :: base, width
        integer :: err
        do base=0_8,size(a,kind=8)-1,chunk_entries
            width = min(chunk_entries,size(a,kind=8)-base)
            call MPI_Bcast(a(base+1:base+width),int(width),MPI_INTEGER,0,comm,err)
        end do
    end subroutine
end module BESLE_MPI
