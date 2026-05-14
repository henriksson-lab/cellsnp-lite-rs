use std::{
    ffi::{c_char, c_int, c_void, CStr},
    ptr, slice,
};

use flate2::{Compress, Compression, Decompress, FlushCompress, FlushDecompress, Status};

use super::{
    c_compat,
    hts::{ed_is_big, BGZF},
};

const BGZF_MAX_BLOCK_SIZE: usize = 0x10000;
const BGZF_BLOCK_SIZE: usize = 0xff00;
const BLOCK_HEADER_LENGTH: usize = 18;
const BLOCK_FOOTER_LENGTH: usize = 8;

const BGZF_ERR_ZLIB: u32 = 1;
const BGZF_ERR_HEADER: u32 = 2;
const BGZF_ERR_IO: u32 = 4;
const BGZF_ERR_MISUSE: u32 = 8;
const BGZF_ERR_CRC: u32 = 32;

const SEEK_SET: c_int = 0;
const EOF_BLOCK: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

fn flag(fp: *const BGZF, bit: u32) -> bool {
    unsafe { ((*fp).bitfields & (1 << bit)) != 0 }
}

unsafe fn set_flag(fp: *mut BGZF, bit: u32, value: bool) {
    if value {
        (*fp).bitfields |= 1 << bit;
    } else {
        (*fp).bitfields &= !(1 << bit);
    }
}

unsafe fn errcode(fp: *const BGZF) -> u32 {
    (*fp).bitfields & 0xffff
}

unsafe fn add_errcode(fp: *mut BGZF, err: u32) {
    (*fp).bitfields |= err & 0xffff;
}

unsafe fn set_compress_level(fp: *mut BGZF, level: c_int) {
    (*fp).bitfields &= !(0x1ff << 20);
    (*fp).bitfields |= ((level as u32) & 0x1ff) << 20;
}

fn unpack_u16(buf: &[u8]) -> u16 {
    u16::from_le_bytes([buf[0], buf[1]])
}

fn unpack_u32(buf: &[u8]) -> u32 {
    u32::from_le_bytes([buf[0], buf[1], buf[2], buf[3]])
}

fn check_header(header: &[u8]) -> c_int {
    if header.len() < BLOCK_HEADER_LENGTH {
        return -2;
    }
    if header[0] != 31 || header[1] != 139 || header[2] != 8 {
        return -2;
    }
    if (header[3] & 4) == 0 {
        return -1;
    }
    if unpack_u16(&header[10..12]) != 6 {
        return -2;
    }
    if &header[12..16] != b"BC\x02\x00" {
        return -1;
    }
    0
}

fn crc32(bytes: &[u8]) -> u32 {
    let mut crc = !0u32;
    for &byte in bytes {
        crc ^= byte as u32;
        for _ in 0..8 {
            crc = if crc & 1 != 0 {
                (crc >> 1) ^ 0xedb8_8320
            } else {
                crc >> 1
            };
        }
    }
    !crc
}

fn fd_to_ptr(fd: c_int) -> *mut super::hts::hFILE {
    (fd as isize + 1) as usize as *mut super::hts::hFILE
}

fn ptr_to_fd(ptr: *mut super::hts::hFILE) -> c_int {
    (ptr as usize as isize - 1) as c_int
}

fn mode_has(mode: &[u8], needle: u8) -> bool {
    mode.contains(&needle)
}

unsafe fn fd_read(fd: c_int, buffer: *mut c_void, nbytes: usize) -> isize {
    libc::read(fd, buffer, nbytes)
}

unsafe fn fd_write(fd: c_int, buffer: *const c_void, nbytes: usize) -> isize {
    libc::write(fd, buffer, nbytes)
}

unsafe fn fd_seek(fd: c_int, offset: i64, whence: c_int) -> i64 {
    libc::lseek(fd, offset as libc::off_t, whence) as i64
}

unsafe fn fd_tell(fd: c_int) -> i64 {
    fd_seek(fd, 0, libc::SEEK_CUR)
}

fn mode2level(mode: &[u8]) -> c_int {
    if mode_has(mode, b'u') {
        return -2;
    }
    mode.iter()
        .copied()
        .find(u8::is_ascii_digit)
        .map(|b| (b - b'0') as c_int)
        .unwrap_or(-1)
}

unsafe fn bgzf_read_init(fd: c_int) -> *mut BGZF {
    let mut magic = [0u8; BLOCK_HEADER_LENGTH];
    let n = fd_read(fd, magic.as_mut_ptr().cast(), magic.len());
    if n < 0 {
        return ptr::null_mut();
    }
    if fd_seek(fd, 0, SEEK_SET) < 0 {
        return ptr::null_mut();
    }

    let fp = c_compat::calloc(1, std::mem::size_of::<BGZF>() as u64).cast::<BGZF>();
    if fp.is_null() {
        return ptr::null_mut();
    }

    let blocks = c_compat::malloc((2 * BGZF_MAX_BLOCK_SIZE) as u64);
    if blocks.is_null() {
        c_compat::free(fp.cast());
        return ptr::null_mut();
    }

    (*fp).uncompressed_block = blocks;
    (*fp).compressed_block = (blocks.cast::<u8>()).add(BGZF_MAX_BLOCK_SIZE).cast();
    set_flag(fp, 17, false);
    set_flag(
        fp,
        30,
        n == BLOCK_HEADER_LENGTH as isize && magic[0] == 0x1f && magic[1] == 0x8b,
    );
    set_flag(
        fp,
        31,
        flag(fp, 30) && !((magic[3] & 4) != 0 && &magic[12..16] == b"BC\x02\x00"),
    );
    (*fp).fp = fd_to_ptr(fd);
    fp
}

unsafe fn bgzf_write_init(fd: c_int, mode: &[u8]) -> *mut BGZF {
    let fp = c_compat::calloc(1, std::mem::size_of::<BGZF>() as u64).cast::<BGZF>();
    if fp.is_null() {
        return ptr::null_mut();
    }
    set_flag(fp, 17, true);
    (*fp).fp = fd_to_ptr(fd);

    let level = mode2level(mode);
    if level == -2 {
        set_flag(fp, 30, false);
        set_compress_level(fp, level);
        return fp;
    }

    let blocks = c_compat::malloc((2 * BGZF_MAX_BLOCK_SIZE) as u64);
    if blocks.is_null() {
        c_compat::free(fp.cast());
        return ptr::null_mut();
    }
    (*fp).uncompressed_block = blocks;
    (*fp).compressed_block = (blocks.cast::<u8>()).add(BGZF_MAX_BLOCK_SIZE).cast();
    set_flag(fp, 30, true);
    set_compress_level(fp, if level < 0 || level > 9 { 6 } else { level });
    fp
}

unsafe fn bgzf_free_without_hclose(fp: *mut BGZF) {
    if fp.is_null() {
        return;
    }
    c_compat::free((*fp).uncompressed_block);
    c_compat::free(fp.cast());
}

unsafe fn compress_level(fp: *const BGZF) -> c_int {
    let raw = (((*fp).bitfields >> 20) & 0x1ff) as i32;
    if raw & 0x100 != 0 {
        raw | !0x1ff
    } else {
        raw
    }
}

unsafe fn deflate_block(fp: *mut BGZF, block_length: usize) -> c_int {
    let input = slice::from_raw_parts((*fp).uncompressed_block.cast::<u8>(), block_length);
    let output =
        slice::from_raw_parts_mut((*fp).compressed_block.cast::<u8>(), BGZF_MAX_BLOCK_SIZE);
    output[..BLOCK_HEADER_LENGTH]
        .copy_from_slice(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 0, 0]);

    let level = compress_level(fp).clamp(0, 9) as u32;
    let mut encoder = Compress::new(Compression::new(level), false);
    let status = encoder.compress(
        input,
        &mut output[BLOCK_HEADER_LENGTH..BGZF_MAX_BLOCK_SIZE - BLOCK_FOOTER_LENGTH],
        FlushCompress::Finish,
    );
    match status {
        Ok(Status::StreamEnd) => {}
        _ => {
            add_errcode(fp, BGZF_ERR_ZLIB);
            return -1;
        }
    }
    let compressed_len = encoder.total_out() as usize;
    let total_len = BLOCK_HEADER_LENGTH + compressed_len + BLOCK_FOOTER_LENGTH;
    if total_len > BGZF_MAX_BLOCK_SIZE {
        add_errcode(fp, BGZF_ERR_ZLIB);
        return -1;
    }
    let bsize = (total_len - 1) as u16;
    output[16..18].copy_from_slice(&bsize.to_le_bytes());
    let crc = crc32(input);
    output[BLOCK_HEADER_LENGTH + compressed_len..BLOCK_HEADER_LENGTH + compressed_len + 4]
        .copy_from_slice(&crc.to_le_bytes());
    output[BLOCK_HEADER_LENGTH + compressed_len + 4..total_len]
        .copy_from_slice(&(block_length as u32).to_le_bytes());
    (*fp).block_offset = 0;
    total_len as c_int
}

unsafe fn bgzf_flush(fp: *mut BGZF) -> c_int {
    if !flag(fp, 17) {
        add_errcode(fp, BGZF_ERR_MISUSE);
        return -1;
    }
    if !flag(fp, 30) {
        return 0;
    }
    while (*fp).block_offset > 0 {
        let block_length = deflate_block(fp, (*fp).block_offset as usize);
        if block_length < 0 {
            return -1;
        }
        let written = fd_write(
            ptr_to_fd((*fp).fp),
            (*fp).compressed_block,
            block_length as usize,
        );
        if written != block_length as isize {
            add_errcode(fp, BGZF_ERR_IO);
            return -1;
        }
    }
    0
}

unsafe fn bgzf_htell(fp: *mut BGZF) -> i64 {
    if !flag(fp, 30) {
        (*fp).block_address + (*fp).block_offset as i64
    } else {
        fd_tell(ptr_to_fd((*fp).fp))
    }
}

unsafe fn inflate_block(fp: *mut BGZF, block_length: usize) -> c_int {
    if block_length < BLOCK_HEADER_LENGTH + BLOCK_FOOTER_LENGTH {
        add_errcode(fp, BGZF_ERR_HEADER);
        return -1;
    }
    let compressed = slice::from_raw_parts((*fp).compressed_block.cast::<u8>(), block_length);
    let payload_end = block_length - BLOCK_FOOTER_LENGTH;
    let expected_crc = unpack_u32(&compressed[payload_end..payload_end + 4]);
    let expected_len = unpack_u32(&compressed[payload_end + 4..payload_end + 8]) as usize;
    let out = slice::from_raw_parts_mut((*fp).uncompressed_block.cast::<u8>(), BGZF_MAX_BLOCK_SIZE);
    let mut decoder = Decompress::new(false);
    let status = decoder.decompress(
        &compressed[BLOCK_HEADER_LENGTH..payload_end],
        out,
        FlushDecompress::Finish,
    );
    match status {
        Ok(Status::StreamEnd) | Ok(Status::BufError) | Ok(Status::Ok) => {}
        Err(_) => {
            add_errcode(fp, BGZF_ERR_ZLIB);
            return -1;
        }
    }
    let written = decoder.total_out() as usize;
    if written != expected_len {
        add_errcode(fp, BGZF_ERR_ZLIB);
        return -1;
    }
    if crc32(&out[..written]) != expected_crc {
        add_errcode(fp, BGZF_ERR_CRC);
        return -1;
    }
    written as c_int
}

unsafe fn bgzf_read_block(fp: *mut BGZF) -> c_int {
    if errcode(fp) != 0 {
        return -1;
    }
    let mut header = [0u8; BLOCK_HEADER_LENGTH];
    let mut block_address = bgzf_htell(fp);

    if !flag(fp, 30) {
        let count = fd_read(
            ptr_to_fd((*fp).fp),
            (*fp).uncompressed_block,
            BGZF_MAX_BLOCK_SIZE,
        );
        if count < 0 {
            add_errcode(fp, BGZF_ERR_IO);
            return -1;
        }
        if count == 0 {
            (*fp).block_length = 0;
            return 0;
        }
        if (*fp).block_length != 0 {
            (*fp).block_offset = 0;
        }
        (*fp).block_address = block_address;
        (*fp).block_length = count as c_int;
        return 0;
    }

    if flag(fp, 31) {
        add_errcode(fp, BGZF_ERR_ZLIB);
        return -1;
    }

    loop {
        let count = fd_read(
            ptr_to_fd((*fp).fp),
            header.as_mut_ptr().cast(),
            header.len(),
        );
        if count == 0 {
            if !flag(fp, 29) && !flag(fp, 18) {
                set_flag(fp, 18, true);
            }
            (*fp).block_length = 0;
            return 0;
        }
        let ret = check_header(&header);
        if count != header.len() as isize || ret != 0 {
            add_errcode(fp, BGZF_ERR_HEADER);
            return -1;
        }
        let block_length = unpack_u16(&header[16..18]) as usize + 1;
        if !(BLOCK_HEADER_LENGTH..=BGZF_MAX_BLOCK_SIZE).contains(&block_length) {
            add_errcode(fp, BGZF_ERR_HEADER);
            return -1;
        }
        ptr::copy_nonoverlapping(
            header.as_ptr(),
            (*fp).compressed_block.cast::<u8>(),
            BLOCK_HEADER_LENGTH,
        );
        let remaining = block_length - BLOCK_HEADER_LENGTH;
        let read = fd_read(
            ptr_to_fd((*fp).fp),
            (*fp)
                .compressed_block
                .cast::<u8>()
                .add(BLOCK_HEADER_LENGTH)
                .cast(),
            remaining,
        );
        if read != remaining as isize {
            add_errcode(fp, BGZF_ERR_IO);
            return -1;
        }
        let count = inflate_block(fp, block_length);
        if count < 0 {
            return -1;
        }
        set_flag(fp, 29, count == 0);
        if count != 0 {
            if (*fp).block_length != 0 {
                (*fp).block_offset = 0;
            }
            (*fp).block_address = block_address;
            (*fp).block_clength = block_length as c_int;
            (*fp).block_length = count;
            return 0;
        }
        block_address = bgzf_htell(fp);
    }
}

pub unsafe fn bgzf_open(path: *const c_char, mode: *const c_char) -> *mut BGZF {
    if path.is_null() || mode.is_null() {
        *c_compat::__errno_location() = c_compat::EINVAL;
        return ptr::null_mut();
    }
    let mode_bytes = CStr::from_ptr(mode).to_bytes();
    if mode_has(mode_bytes, b'r') {
        let fd = libc::open(path, libc::O_RDONLY);
        if fd < 0 {
            return ptr::null_mut();
        }
        let fp = bgzf_read_init(fd);
        if fp.is_null() {
            libc::close(fd);
            return ptr::null_mut();
        }
        if flag(fp, 31) {
            bgzf_free_without_hclose(fp);
            libc::close(fd);
            *c_compat::__errno_location() = c_compat::ENOEXEC;
            return ptr::null_mut();
        }
        set_flag(fp, 19, ed_is_big() != 0);
        fp
    } else if mode_has(mode_bytes, b'w') || mode_has(mode_bytes, b'a') {
        if mode_has(mode_bytes, b'g') {
            *c_compat::__errno_location() = c_compat::EINVAL;
            return ptr::null_mut();
        }
        let flags = if mode_has(mode_bytes, b'a') {
            libc::O_CREAT | libc::O_WRONLY | libc::O_APPEND
        } else {
            libc::O_CREAT | libc::O_WRONLY | libc::O_TRUNC
        };
        let fd = libc::open(path, flags, 0o666);
        if fd < 0 {
            return ptr::null_mut();
        }
        let fp = bgzf_write_init(fd, mode_bytes);
        if fp.is_null() {
            libc::close(fd);
            return ptr::null_mut();
        }
        set_flag(fp, 19, ed_is_big() != 0);
        fp
    } else {
        *c_compat::__errno_location() = c_compat::EINVAL;
        ptr::null_mut()
    }
}

pub unsafe fn bgzf_close(fp: *mut BGZF) -> c_int {
    if fp.is_null() {
        return -1;
    }
    if flag(fp, 17) && flag(fp, 30) {
        if bgzf_flush(fp) != 0 {
            let _ = libc::close(ptr_to_fd((*fp).fp));
            bgzf_free_without_hclose(fp);
            return -1;
        }
        let block_length = deflate_block(fp, 0);
        if block_length < 0
            || fd_write(
                ptr_to_fd((*fp).fp),
                (*fp).compressed_block,
                block_length as usize,
            ) != block_length as isize
        {
            let _ = libc::close(ptr_to_fd((*fp).fp));
            bgzf_free_without_hclose(fp);
            return -1;
        }
    }
    let had_error = errcode(fp) != 0;
    let ret = libc::close(ptr_to_fd((*fp).fp));
    c_compat::free((*fp).uncompressed_block);
    c_compat::free(fp.cast());
    if ret != 0 || had_error {
        -1
    } else {
        0
    }
}

pub unsafe fn bgzf_read(fp: *mut BGZF, data: *mut c_void, length: usize) -> isize {
    if length == 0 {
        return 0;
    }
    if fp.is_null() || flag(fp, 17) {
        return -1;
    }
    let mut bytes_read = 0usize;
    let mut output = data.cast::<u8>();
    while bytes_read < length {
        let mut available = (*fp).block_length - (*fp).block_offset;
        if available <= 0 {
            if bgzf_read_block(fp) != 0 {
                add_errcode(fp, BGZF_ERR_ZLIB);
                return -1;
            }
            available = (*fp).block_length - (*fp).block_offset;
            if available == 0 {
                if (*fp).block_length == 0 {
                    break;
                }
                (*fp).block_address = bgzf_htell(fp);
                (*fp).block_offset = 0;
                (*fp).block_length = 0;
                continue;
            }
            if available < 0 {
                add_errcode(fp, BGZF_ERR_MISUSE);
                return -1;
            }
        }
        let copy_length = (length - bytes_read).min(available as usize);
        ptr::copy_nonoverlapping(
            (*fp)
                .uncompressed_block
                .cast::<u8>()
                .add((*fp).block_offset as usize),
            output,
            copy_length,
        );
        (*fp).block_offset += copy_length as c_int;
        output = output.add(copy_length);
        bytes_read += copy_length;
        if (*fp).block_offset == (*fp).block_length {
            (*fp).block_address = bgzf_htell(fp);
            (*fp).block_offset = 0;
            (*fp).block_length = 0;
        }
    }
    (*fp).uncompressed_address += bytes_read as i64;
    bytes_read as isize
}

pub unsafe fn bgzf_write(fp: *mut BGZF, data: *const c_void, length: usize) -> isize {
    if fp.is_null() || !flag(fp, 17) {
        return -1;
    }
    if length == 0 {
        return 0;
    }
    if !flag(fp, 30) {
        let written = fd_write(ptr_to_fd((*fp).fp), data, length);
        if written < 0 {
            add_errcode(fp, BGZF_ERR_IO);
        }
        return written;
    }
    let mut written = 0usize;
    while written < length {
        let available = BGZF_BLOCK_SIZE - (*fp).block_offset as usize;
        let copy_length = (length - written).min(available);
        ptr::copy_nonoverlapping(
            data.cast::<u8>().add(written),
            (*fp)
                .uncompressed_block
                .cast::<u8>()
                .add((*fp).block_offset as usize),
            copy_length,
        );
        (*fp).block_offset += copy_length as c_int;
        written += copy_length;
        if (*fp).block_offset as usize == BGZF_BLOCK_SIZE && bgzf_flush(fp) != 0 {
            return -1;
        }
    }
    written as isize
}

pub unsafe fn bgzf_seek(fp: *mut BGZF, pos: i64, whence: c_int) -> i64 {
    if fp.is_null() || flag(fp, 17) || whence != SEEK_SET || flag(fp, 31) {
        if !fp.is_null() {
            add_errcode(fp, BGZF_ERR_MISUSE);
        }
        return -1;
    }
    (*fp).seeked = pos;
    if fd_seek(ptr_to_fd((*fp).fp), pos >> 16, SEEK_SET) < 0 {
        add_errcode(fp, BGZF_ERR_IO);
        return -1;
    }
    (*fp).block_length = 0;
    (*fp).block_address = pos >> 16;
    (*fp).block_offset = (pos & 0xffff) as c_int;
    0
}

pub unsafe fn bgzf_useek(fp: *mut BGZF, uoffset: i64, where_: c_int) -> c_int {
    if fp.is_null() || flag(fp, 17) || where_ != SEEK_SET || flag(fp, 31) {
        if !fp.is_null() {
            add_errcode(fp, BGZF_ERR_MISUSE);
        }
        return -1;
    }
    if uoffset >= (*fp).uncompressed_address - (*fp).block_offset as i64
        && uoffset
            < (*fp).uncompressed_address + (*fp).block_length as i64 - (*fp).block_offset as i64
    {
        (*fp).block_offset += (uoffset - (*fp).uncompressed_address) as c_int;
        (*fp).uncompressed_address = uoffset;
        return 0;
    }
    if !flag(fp, 30) {
        if fd_seek(ptr_to_fd((*fp).fp), uoffset, SEEK_SET) < 0 {
            add_errcode(fp, BGZF_ERR_IO);
            return -1;
        }
        (*fp).block_length = 0;
        (*fp).block_address = uoffset;
        (*fp).block_offset = 0;
        if bgzf_read_block(fp) < 0 {
            add_errcode(fp, BGZF_ERR_IO);
            return -1;
        }
        (*fp).uncompressed_address = uoffset;
        return 0;
    }
    add_errcode(fp, BGZF_ERR_IO);
    -1
}

pub unsafe fn bgzf_check_EOF(fp: *mut BGZF) -> c_int {
    if fp.is_null() || !flag(fp, 30) || flag(fp, 31) {
        return 0;
    }
    let fd = ptr_to_fd((*fp).fp);
    let offset = fd_tell(fd);
    if offset < EOF_BLOCK.len() as i64 {
        return 0;
    }
    let mut buf = [0u8; 28];
    if fd_seek(fd, -(EOF_BLOCK.len() as i64), libc::SEEK_END) < 0 {
        return 0;
    }
    let n = fd_read(fd, buf.as_mut_ptr().cast(), buf.len());
    let _ = fd_seek(fd, offset, SEEK_SET);
    if n == buf.len() as isize && buf == EOF_BLOCK {
        1
    } else {
        0
    }
}

pub unsafe fn bgzf_peek(fp: *mut BGZF) -> c_int {
    if fp.is_null() {
        return -2;
    }
    let mut available = (*fp).block_length - (*fp).block_offset;
    if available <= 0 && bgzf_read_block(fp) < 0 {
        add_errcode(fp, BGZF_ERR_ZLIB);
        return -2;
    }
    available = (*fp).block_length - (*fp).block_offset;
    if available != 0 {
        *(*fp)
            .uncompressed_block
            .cast::<u8>()
            .add((*fp).block_offset as usize) as c_int
    } else {
        -1
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{
        ffi::CString,
        fs::File,
        io::{Read, Write},
    };

    #[test]
    fn translated_bgzf_reads_and_seeks_noodles_bgzf_file() {
        let path = std::env::temp_dir().join(format!(
            "cellsnp-lite-bgzf-{}-{}.gz",
            std::process::id(),
            "read_seek"
        ));
        let payload = b"abcdef0123456789".repeat(8192);
        {
            let file = File::create(&path).unwrap();
            let mut writer = noodles::bgzf::io::Writer::new(file);
            writer.write_all(&payload).unwrap();
            writer.finish().unwrap();
        }

        let path_c = CString::new(super::super::path_bytes(&path).as_ref()).unwrap();
        unsafe {
            let fp = bgzf_open(path_c.as_ptr(), b"r\0".as_ptr().cast());
            assert!(!fp.is_null());

            let mut buf = vec![0u8; payload.len()];
            assert_eq!(
                bgzf_read(fp, buf.as_mut_ptr().cast(), buf.len()),
                buf.len() as isize
            );
            assert_eq!(buf, payload);
            assert_eq!(bgzf_check_EOF(fp), 1);

            assert_eq!(bgzf_seek(fp, 0, 0), 0);
            assert_eq!(bgzf_peek(fp), b'a' as c_int);

            let mut small = [0u8; 6];
            assert_eq!(bgzf_read(fp, small.as_mut_ptr().cast(), small.len()), 6);
            assert_eq!(&small, b"abcdef");
            assert_eq!(bgzf_close(fp), 0);
        }

        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn translated_bgzf_writes_readable_bgzf_file() {
        let path = std::env::temp_dir().join(format!(
            "cellsnp-lite-bgzf-{}-{}.gz",
            std::process::id(),
            "write"
        ));
        let payload = b"translated-bgzf-write\n".repeat(7000);
        let path_c = CString::new(super::super::path_bytes(&path).as_ref()).unwrap();

        unsafe {
            let fp = bgzf_open(path_c.as_ptr(), b"w\0".as_ptr().cast());
            assert!(!fp.is_null());
            assert_eq!(
                bgzf_write(fp, payload.as_ptr().cast(), payload.len()),
                payload.len() as isize
            );
            assert_eq!(bgzf_close(fp), 0);
        }

        let file = File::open(&path).unwrap();
        let mut reader = noodles::bgzf::io::Reader::new(file);
        let mut decoded = Vec::new();
        reader.read_to_end(&mut decoded).unwrap();
        assert_eq!(decoded, payload);

        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn crc32_matches_known_vector() {
        assert_eq!(crc32(b"123456789"), 0xcbf4_3926);
    }
}
